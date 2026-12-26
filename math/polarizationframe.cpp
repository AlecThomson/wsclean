#include "polarizationframe.h"

#include <cmath>
#include <filesystem>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <fitsio.h>

#include <aocommon/imagecoordinates.h>
#include <aocommon/logger.h>

#include <schaapcommon/threading/staticfor.h>

#include "../io/fitsiomutex.h"
#include "../io/imagefilename.h"
#include "../main/settings.h"

using aocommon::Logger;
using aocommon::Polarization;

namespace wsclean::math {

namespace {

constexpr const char* kFrameKeyword = "POLFRAME";
constexpr const char* kRaKeyword = "POLRA";
constexpr const char* kDecKeyword = "POLDEC";
constexpr double kDegree = M_PI / 180.0;

enum class Direction { kToNorth, kToFixed };

void CheckFitsStatus(int status, const std::string& filename) {
  if (status) {
    char text[FLEN_STATUS];
    fits_get_errstatus(status, text);
    throw std::runtime_error("Error while correcting polarization angles in '" + filename +
                             "': " + text);
  }
}

// Rotates q and u, which have the coordinates of the reader. Pixels beyond the horizon have no
// celestial coordinates and are not changed.
void Rotate(const aocommon::FitsReader& reader, double reference_ra, double reference_dec,
            Direction direction, aocommon::Image& q, aocommon::Image& u) {
  const size_t width = reader.ImageWidth();
  const size_t height = reader.ImageHeight();
  const double sign = direction == Direction::kToNorth ? 1.0 : -1.0;
  schaapcommon::StaticFor<size_t> loop;
  loop.Run(0, height, [&](size_t y_start, size_t y_end) {
    for (size_t y = y_start; y != y_end; ++y) {
      for (size_t x = 0; x != width; ++x) {
        double l;
        double m;
        aocommon::ImageCoordinates::XYToLM(x, y, reader.PixelSizeX(), reader.PixelSizeY(), width,
                                           height, l, m);
        l += reader.LShift();
        m += reader.MShift();
        if (l * l + m * m >= 1.0) continue;
        double ra;
        double dec;
        aocommon::ImageCoordinates::LMToRaDec(l, m, reader.PhaseCentreRA(), reader.PhaseCentreDec(),
                                              ra, dec);
        const double angle =
            2.0 * sign * PolarizationFrameAngle(ra, dec, reference_ra, reference_dec);
        const double cos_angle = std::cos(angle);
        const double sin_angle = std::sin(angle);
        const size_t index = y * width + x;
        const double q_value = q[index];
        const double u_value = u[index];
        q[index] = q_value * cos_angle - u_value * sin_angle;
        u[index] = q_value * sin_angle + u_value * cos_angle;
      }
    }
  });
}

// Replaces the pixels and the frame keyword, and leaves the rest of the file as it is.
void UpdateFile(const std::string& filename, aocommon::Image& image) {
  fitsfile* file = nullptr;
  int status = 0;
  fits_open_file(&file, filename.c_str(), READWRITE, &status);
  CheckFitsStatus(status, filename);
  fits_write_img(file, TFLOAT, 1, image.Size(), image.Data(), &status);
  fits_update_key(file, TSTRING, kFrameKeyword, const_cast<char*>("NORTH"),
                  "Q,U angles from north at each pixel", &status);
  int close_status = 0;
  fits_close_file(file, &close_status);
  CheckFitsStatus(status ? status : close_status, filename);
}

void CorrectPair(const std::string& q_filename, const std::string& u_filename) {
  if (!std::filesystem::exists(q_filename) || !std::filesystem::exists(u_filename)) return;

  std::lock_guard fits_lock(io::FitsIOMutex());
  aocommon::Image q;
  aocommon::Image u;
  {
    aocommon::FitsReader q_reader(q_filename);
    aocommon::FitsReader u_reader(u_filename);
    const std::optional<PolarizationFrame> q_frame = ReadPolarizationFrame(q_reader);
    const std::optional<PolarizationFrame> u_frame = ReadPolarizationFrame(u_reader);
    const bool is_q_fixed = q_frame && !q_frame->is_north;
    const bool is_u_fixed = u_frame && !u_frame->is_north;
    if (!is_q_fixed && !is_u_fixed) return;
    if (is_q_fixed != is_u_fixed || q_frame->ra != u_frame->ra || q_frame->dec != u_frame->dec) {
      throw std::runtime_error("Can't correct polarization angles: " + q_filename + " and " +
                               u_filename + " are in different polarization frames");
    }
    q = aocommon::Image(q_reader.ImageWidth(), q_reader.ImageHeight());
    u = aocommon::Image(u_reader.ImageWidth(), u_reader.ImageHeight());
    q_reader.Read(q.Data());
    u_reader.Read(u.Data());
    Rotate(q_reader, *q_frame->ra, *q_frame->dec, Direction::kToNorth, q, u);
  }
  Logger::Debug << "Correcting polarization angles in " << q_filename << " and " << u_filename
                << ".\n";
  UpdateFile(q_filename, q);
  UpdateFile(u_filename, u);
}

}  // namespace

double PolarizationFrameAngle(double ra, double dec, double reference_ra, double reference_dec) {
  const double delta_ra = ra - reference_ra;
  return std::atan2(std::sin(reference_dec) * std::sin(delta_ra),
                    std::cos(reference_dec) * std::cos(dec) +
                        std::sin(reference_dec) * std::sin(dec) * std::cos(delta_ra));
}

std::optional<PolarizationFrame> ReadPolarizationFrame(aocommon::FitsReader& reader) {
  std::string name;
  if (!reader.ReadStringKeyIfExists(kFrameKeyword, name)) return std::nullopt;
  if (name != "NORTH" && name != "FIXED") {
    throw std::runtime_error("Unknown value '" + name + "' for " + kFrameKeyword + " in " +
                             reader.Filename());
  }
  PolarizationFrame frame;
  frame.is_north = name == "NORTH";
  double ra;
  double dec;
  if (reader.ReadDoubleKeyIfExists(kRaKeyword, ra) &&
      reader.ReadDoubleKeyIfExists(kDecKeyword, dec)) {
    frame.ra = ra * kDegree;
    frame.dec = dec * kDegree;
  } else if (!frame.is_north) {
    throw std::runtime_error(reader.Filename() + " has a FIXED polarization frame, but no " +
                             kRaKeyword + " and " + kDecKeyword);
  }
  return frame;
}

void SetFixedPolarizationFrame(aocommon::FitsWriter& writer, double reference_ra,
                               double reference_dec) {
  writer.SetExtraKeyword(kFrameKeyword, "FIXED");
  writer.SetExtraKeyword(kRaKeyword, reference_ra / kDegree);
  writer.SetExtraKeyword(kDecKeyword, reference_dec / kDegree);
}

void CopyPolarizationFrame(aocommon::FitsReader& reader, aocommon::FitsWriter& writer) {
  for (const char* keyword : {kFrameKeyword, kRaKeyword, kDecKeyword}) {
    writer.RemoveExtraKeyword(keyword);
  }
  writer.CopyStringKeywordIfExists(reader, kFrameKeyword);
  writer.CopyDoubleKeywordIfExists(reader, kRaKeyword);
  writer.CopyDoubleKeywordIfExists(reader, kDecKeyword);
}

void CorrectPolarizationAngles(const Settings& settings, size_t interval_index) {
  Logger::Info << "Rotating Stokes Q and U to north at each pixel...\n";

  std::vector<std::string> suffixes;
  for (const char* kind : {"dirty", "image", "residual", "model"}) {
    for (const char* correction : {"", "-pb", "-fpb"}) {
      suffixes.push_back(std::string("-") + kind + correction + ".fits");
    }
  }

  const auto correct = [&](const std::string& q_prefix, const std::string& u_prefix) {
    for (const std::string& suffix : suffixes) CorrectPair(q_prefix + suffix, u_prefix + suffix);
    // The iteration residuals are numbered from 1 without gaps, unless only the first is saved.
    for (size_t i = 1; i <= settings.major_iteration_count; ++i) {
      const std::string suffix = "-iter" + std::to_string(i) + "-residual.fits";
      if (!std::filesystem::exists(q_prefix + suffix)) break;
      CorrectPair(q_prefix + suffix, u_prefix + suffix);
    }
  };

  for (size_t channel = 0; channel != settings.channels_out; ++channel) {
    correct(
        ImageFilename::GetPrefix(settings, Polarization::StokesQ, channel, interval_index, false),
        ImageFilename::GetPrefix(settings, Polarization::StokesU, channel, interval_index, false));
  }
  if (settings.channels_out > 1) {
    correct(ImageFilename::GetMFSPrefix(settings, Polarization::StokesQ, interval_index,
                                        ImageFilenameType::Normal),
            ImageFilename::GetMFSPrefix(settings, Polarization::StokesU, interval_index,
                                        ImageFilenameType::Normal));
  }
}

void ReadImageInFixedFrame(const Settings& settings, aocommon::FitsReader& reader,
                           Polarization polarization, const std::string& counterpart_filename,
                           aocommon::Image& image) {
  reader.Read(image.Data());
  if (polarization != Polarization::StokesQ && polarization != Polarization::StokesU) return;
  const std::optional<PolarizationFrame> frame = ReadPolarizationFrame(reader);
  if (!frame || !frame->is_north) return;

  if (settings.polarizations.count(Polarization::StokesQ) == 0 ||
      settings.polarizations.count(Polarization::StokesU) == 0) {
    throw std::runtime_error(reader.Filename() +
                             " is referenced to north at each pixel. To use it as input, both "
                             "Stokes Q and U need to be selected with -pol");
  }
  aocommon::FitsReader counterpart_reader(counterpart_filename);
  const std::optional<PolarizationFrame> counterpart_frame =
      ReadPolarizationFrame(counterpart_reader);
  if (!counterpart_frame || !counterpart_frame->is_north || counterpart_frame->ra != frame->ra ||
      counterpart_frame->dec != frame->dec ||
      counterpart_reader.ImageWidth() != reader.ImageWidth() ||
      counterpart_reader.ImageHeight() != reader.ImageHeight()) {
    throw std::runtime_error(reader.Filename() + " and " + counterpart_filename +
                             " have different polarization frames or sizes");
  }

  double reference_ra;
  double reference_dec;
  if (frame->ra && frame->dec) {
    reference_ra = *frame->ra;
    reference_dec = *frame->dec;
  } else if (settings.pol_ref_direction) {
    std::tie(reference_ra, reference_dec) = *settings.pol_ref_direction;
  } else {
    throw std::runtime_error(reader.Filename() +
                             " is referenced to north at each pixel, but has no POLRA and POLDEC "
                             "keywords. Specify -pol-ref-direction");
  }

  Logger::Debug << "Rotating " << reader.Filename() << " back from north at each pixel.\n";
  aocommon::Image counterpart(reader.ImageWidth(), reader.ImageHeight());
  counterpart_reader.Read(counterpart.Data());
  const bool is_q = polarization == Polarization::StokesQ;
  Rotate(reader, reference_ra, reference_dec, Direction::kToFixed, is_q ? image : counterpart,
         is_q ? counterpart : image);
}

}  // namespace wsclean::math
