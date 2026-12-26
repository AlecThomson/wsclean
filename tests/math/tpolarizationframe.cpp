#include "../../math/polarizationframe.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <string>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/imagecoordinates.h>
#include <aocommon/polarization.h>

#include <boost/test/unit_test.hpp>

#include "../../io/imagefilename.h"
#include "../../main/settings.h"
#include "../../structures/primarybeam.h"

using aocommon::Image;
using aocommon::Polarization;

namespace wsclean::math {

namespace {
constexpr double kDegree = M_PI / 180.0;
constexpr size_t kWidth = 16;
constexpr size_t kHeight = 12;
constexpr double kPixelScale = 0.5 * kDegree;
constexpr double kPhaseCentreRa = 0.3;
constexpr double kPhaseCentreDec = -80.0 * kDegree;
constexpr double kLShift = 0.01;
constexpr double kMShift = -0.02;
// Not equal to the phase centre, as is the case for the beams of a phased array feed.
constexpr double kReferenceRa = 0.5;
constexpr double kReferenceDec = -78.0 * kDegree;

using Vector = std::array<double, 3>;

double Dot(const Vector& a, const Vector& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vector North(double ra, double dec) {
  return {-std::sin(dec) * std::cos(ra), -std::sin(dec) * std::sin(ra), std::cos(dec)};
}
Vector East(double ra) { return {-std::sin(ra), std::cos(ra), 0.0}; }

Settings MakeSettings(const std::string& prefix) {
  Settings settings;
  settings.prefix_name = prefix;
  settings.polarizations = {Polarization::StokesQ, Polarization::StokesU};
  settings.correct_pa = true;
  return settings;
}

Image MakeImage(float offset) {
  Image image(kWidth, kHeight);
  for (size_t i = 0; i != image.Size(); ++i) image[i] = offset + std::sin(0.7 * i + offset);
  return image;
}

void Write(const std::string& filename, const Image& image, bool has_frame) {
  aocommon::FitsWriter writer;
  writer.SetImageDimensions(kWidth, kHeight, kPhaseCentreRa, kPhaseCentreDec, kPixelScale,
                            kPixelScale);
  writer.SetPhaseCentreShift(kLShift, kMShift);
  writer.SetExtraKeyword("WSCNVIS", 42.0);
  if (has_frame) SetFixedPolarizationFrame(writer, kReferenceRa, kReferenceDec);
  writer.Write(filename, image.Data());
}

Image Read(const std::string& filename) {
  aocommon::FitsReader reader(filename);
  Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());
  return image;
}

void CheckClose(const Image& a, const Image& b) {
  BOOST_REQUIRE_EQUAL(a.Size(), b.Size());
  for (size_t i = 0; i != a.Size(); ++i) BOOST_CHECK_SMALL(a[i] - b[i], 2e-6f);
}
}  // namespace

BOOST_AUTO_TEST_SUITE(polarization_frame)

BOOST_AUTO_TEST_CASE(angle) {
  // The angle should be that of north at the reference, projected on the sky at each position.
  for (double reference_dec : {-89.0, -80.0, -30.0, 0.0, 45.0, 85.0}) {
    const Vector reference_north = North(kReferenceRa, reference_dec * kDegree);
    for (double delta_ra : {-120.0, -5.0, 0.0, 1.0, 60.0}) {
      for (double delta_dec : {-3.0, 0.0, 0.9}) {
        const double ra = kReferenceRa + delta_ra * kDegree;
        const double dec = (reference_dec + delta_dec) * kDegree;
        const double expected =
            std::atan2(Dot(reference_north, East(ra)), Dot(reference_north, North(ra, dec)));
        const double angle = PolarizationFrameAngle(ra, dec, kReferenceRa, reference_dec * kDegree);
        BOOST_CHECK_SMALL(std::remainder(angle - expected, 2.0 * M_PI), 1e-12);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(correct_images) {
  const Settings settings = MakeSettings("tpolarizationframe-correct");
  const std::string prefix = settings.prefix_name;
  // Sources with a polarization angle of 30 degrees from local north.
  Image north_q(kWidth, kHeight, std::cos(60.0 * kDegree));
  Image north_u(kWidth, kHeight, std::sin(60.0 * kDegree));
  Image fixed_q(kWidth, kHeight);
  Image fixed_u(kWidth, kHeight);
  for (size_t y = 0; y != kHeight; ++y) {
    for (size_t x = 0; x != kWidth; ++x) {
      double l;
      double m;
      double ra;
      double dec;
      aocommon::ImageCoordinates::XYToLM(x, y, kPixelScale, kPixelScale, kWidth, kHeight, l, m);
      aocommon::ImageCoordinates::LMToRaDec(l + kLShift, m + kMShift, kPhaseCentreRa,
                                            kPhaseCentreDec, ra, dec);
      const Vector reference_north = North(kReferenceRa, kReferenceDec);
      const double frame_angle =
          std::atan2(Dot(reference_north, East(ra)), Dot(reference_north, North(ra, dec)));
      // The same source has a smaller angle when measured from an axis that is turned to the east.
      const double angle = 30.0 * kDegree - frame_angle;
      fixed_q.Value(x, y) = std::cos(2.0 * angle);
      fixed_u.Value(x, y) = std::sin(2.0 * angle);
    }
  }
  Write(prefix + "-Q-image.fits", fixed_q, true);
  Write(prefix + "-U-image.fits", fixed_u, true);

  CorrectPolarizationAngles(settings, 0);
  CheckClose(Read(prefix + "-Q-image.fits"), north_q);
  CheckClose(Read(prefix + "-U-image.fits"), north_u);

  // A second call should not rotate again.
  CorrectPolarizationAngles(settings, 0);
  CheckClose(Read(prefix + "-Q-image.fits"), north_q);

  aocommon::FitsReader reader(prefix + "-Q-image.fits");
  BOOST_CHECK_EQUAL(reader.ReadDoubleKey("WSCNVIS"), 42.0);
  const std::optional<PolarizationFrame> frame = ReadPolarizationFrame(reader);
  BOOST_REQUIRE(frame);
  BOOST_CHECK(frame->is_north);
  BOOST_CHECK_CLOSE(*frame->ra, kReferenceRa, 1e-9);
  BOOST_CHECK_CLOSE(*frame->dec, kReferenceDec, 1e-9);
}

BOOST_AUTO_TEST_CASE(files_without_frame_are_unchanged) {
  const Settings settings = MakeSettings("tpolarizationframe-untagged");
  const std::string prefix = settings.prefix_name;
  const Image q = MakeImage(1.0);
  const Image u = MakeImage(2.0);
  Write(prefix + "-Q-image.fits", q, false);
  Write(prefix + "-U-image.fits", u, false);
  CorrectPolarizationAngles(settings, 0);
  const Image q_result = Read(prefix + "-Q-image.fits");
  BOOST_CHECK_EQUAL_COLLECTIONS(q_result.begin(), q_result.end(), q.begin(), q.end());

  // One of the two in another frame can't be corrected.
  Write(prefix + "-Q-image.fits", q, true);
  BOOST_CHECK_THROW(CorrectPolarizationAngles(settings, 0), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(read_in_fixed_frame) {
  Settings settings = MakeSettings("tpolarizationframe-read");
  const std::string q_filename = settings.prefix_name + "-Q-model.fits";
  const std::string u_filename = settings.prefix_name + "-U-model.fits";
  const Image q = MakeImage(1.0);
  const Image u = MakeImage(2.0);
  Write(q_filename, q, true);
  Write(u_filename, u, true);

  const auto check = [&]() {
    aocommon::FitsReader q_reader(q_filename);
    aocommon::FitsReader u_reader(u_filename);
    Image image(kWidth, kHeight);
    ReadImageInFixedFrame(settings, q_reader, Polarization::StokesQ, u_filename, image);
    CheckClose(image, q);
    ReadImageInFixedFrame(settings, u_reader, Polarization::StokesU, q_filename, image);
    CheckClose(image, u);
  };
  check();
  CorrectPolarizationAngles(settings, 0);
  const Image corrected = Read(q_filename);
  BOOST_CHECK_GT(std::abs(corrected[0] - q[0]), 0.01);
  check();

  // Undoing the rotation requires both Q and U.
  settings.polarizations = {Polarization::StokesQ};
  aocommon::FitsReader reader(q_filename);
  Image image(kWidth, kHeight);
  BOOST_CHECK_THROW(
      ReadImageInFixedFrame(settings, reader, Polarization::StokesQ, u_filename, image),
      std::runtime_error);
}

BOOST_AUTO_TEST_CASE(primary_beam_corrected_images) {
  Settings settings = MakeSettings("tpolarizationframe-pb");
  settings.polarizations = {Polarization::StokesI, Polarization::StokesQ, Polarization::StokesU,
                            Polarization::StokesV};
  settings.trimmed_image_width = kWidth;
  settings.trimmed_image_height = kHeight;
  settings.apply_primary_beam = true;
  const std::string prefix = settings.prefix_name;
  // The diagonal elements of a unitary HMC4x4 matrix are 0, 3, 8 and 15.
  for (size_t i = 0; i != 16; ++i) {
    const bool is_diagonal = i == 0 || i == 3 || i == 8 || i == 15;
    Write(prefix + "-beam-" + std::to_string(i) + ".fits",
          Image(kWidth, kHeight, is_diagonal ? 0.5f : 0.0f), false);
  }
  Write(prefix + "-I-image.fits", MakeImage(0.0), false);
  Write(prefix + "-Q-image.fits", MakeImage(1.0), true);
  Write(prefix + "-U-image.fits", MakeImage(2.0), true);
  Write(prefix + "-V-image.fits", MakeImage(3.0), false);

  aocommon::FitsWriter writer;
  writer.SetImageDimensions(kWidth, kHeight, kPhaseCentreRa, kPhaseCentreDec, kPixelScale,
                            kPixelScale);
  writer.SetPhaseCentreShift(kLShift, kMShift);
  PrimaryBeam(settings).CorrectImages(writer, ImageFilename(0, 0), "image");
  CorrectPolarizationAngles(settings, 0);

  for (const char* polarization : {"-I", "-Q", "-U", "-V"}) {
    aocommon::FitsReader reader(prefix + polarization + "-image-pb.fits");
    const std::optional<PolarizationFrame> frame = ReadPolarizationFrame(reader);
    const bool is_linear = polarization[1] == 'Q' || polarization[1] == 'U';
    BOOST_CHECK_EQUAL(frame && frame->is_north, is_linear);
    Image expected = Read(prefix + polarization + "-image.fits");
    expected *= 2.0f;
    CheckClose(Read(prefix + polarization + "-image-pb.fits"), expected);
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean::math
