#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <random>

#include <boost/test/unit_test.hpp>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/image.h>
#include <aocommon/imagecoordinates.h>

#include "../../gridding/msgridderdata.h"
#include "../../gridding/visibilitymodifier.h"
#include "../../interface/wsclean.h"
#include "../../structures/facetutil.h"
#include "../../structures/observationinfo.h"

namespace wsclean {
namespace {

constexpr float kFluxDensity = 13.0;

InMemoryMs MakeInMemorySet() {
  InMemoryMs ms;
  ms.antenna_names = {"Dish1", "Dish2", "Dish3"};
  const std::vector<aocommon::ChannelInfo> kChannels{aocommon::ChannelInfo(120e6, 5e6),
                                                     aocommon::ChannelInfo(130e6, 5e6),
                                                     aocommon::ChannelInfo(140e6, 5e6)};
  aocommon::BandData band(kChannels, 130e6);
  ms.bands.AddBand(band);
  ms.field_name = "Test field";
  ms.has_frequency_bda = false;
  ms.has_time_bda = false;
  ms.observer = "André";
  ms.phase_centre_dec = M_PI * 0.5;
  ms.phase_centre_ra = 0.0;
  ms.polarizations = {aocommon::PolarizationEnum::XX, aocommon::PolarizationEnum::YY};
  ms.start_time = 61041 * 24.0 * 60.0 * 60.0;  // 1 Jan 2026
  ms.telescope_name = "Test telescope";

  std::mt19937 rng;
  std::uniform_int_distribution<size_t> antenna_distribution(0, 2);
  std::uniform_real_distribution<double> uvw_distribution(-1000.0, 1000.0);
  const size_t kNPolarizations = ms.polarizations.size();

  for (size_t row_index = 0; row_index != 1000; ++row_index) {
    InMemoryRow& row = ms.rows.emplace_back();
    row.antenna1 = antenna_distribution(rng);
    do {
      row.antenna2 = antenna_distribution(rng);
    } while (row.antenna1 == row.antenna2);
    row.data.assign(kChannels.size() * kNPolarizations, kFluxDensity);
    row.data_desc_id = 0;
    row.field_id = 0;
    row.time = ms.start_time;
    row.uvw = {uvw_distribution(rng), uvw_distribution(rng), uvw_distribution(rng)};
    row.weights.assign(kChannels.size() * kNPolarizations, 1.0f);
    row.interval = 42.0;
  }
  return ms;
}

void CheckMetaData(const aocommon::FitsReader& reader) {
  BOOST_REQUIRE_EQUAL(reader.ImageWidth(), 1024);
  BOOST_REQUIRE_EQUAL(reader.ImageHeight(), 1024);
  BOOST_CHECK_CLOSE_FRACTION(reader.PixelSizeX() * 180.0 * 60.0 / M_PI, 1.0, 1e-6);
  BOOST_CHECK_CLOSE_FRACTION(reader.PixelSizeY() * 180.0 * 60.0 / M_PI, 1.0, 1e-6);
}

void CheckCenterPixel(aocommon::FitsReader& reader, float expected_value) {
  aocommon::Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());
  float center_pixel = image.Value(reader.ImageWidth() / 2, reader.ImageHeight() / 2);
  BOOST_CHECK_CLOSE_FRACTION(center_pixel, expected_value, 1e-4);
}

aocommon::Image ReadImage(const std::string& filename) {
  aocommon::FitsReader reader(filename);
  aocommon::Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());
  return image;
}

}  // namespace

BOOST_AUTO_TEST_SUITE(interface)

BOOST_AUTO_TEST_CASE(image) {
  std::vector<InMemoryMs> data = {MakeInMemorySet()};
  const std::string prefix_name = "interface-test";
  const std::string cmd_line = "-name " + prefix_name +
                               " -size 1024 1024 -quiet -scale 1amin -niter "
                               "1000 -mgain 0.8 -auto-threshold 5";
  Image(cmd_line, std::move(data));

  aocommon::FitsReader reader(prefix_name + "-image.fits");
  CheckMetaData(reader);
  CheckCenterPixel(reader, kFluxDensity);

  reader = aocommon::FitsReader(prefix_name + "-model.fits");
  CheckMetaData(reader);
  CheckCenterPixel(reader, kFluxDensity);

  reader = aocommon::FitsReader(prefix_name + "-psf.fits");
  CheckMetaData(reader);
  CheckCenterPixel(reader, 1.0f);

  reader = aocommon::FitsReader(prefix_name + "-residual.fits");
  CheckMetaData(reader);
  aocommon::Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());
  BOOST_CHECK_LT(image.RMS(), 1e-3);

  std::filesystem::remove(prefix_name + "-image.fits");
  std::filesystem::remove(prefix_name + "-model.fits");
  std::filesystem::remove(prefix_name + "-psf.fits");
  std::filesystem::remove(prefix_name + "-residual.fits");
}

BOOST_AUTO_TEST_CASE(overwrite_image_prefix_name) {
  std::vector<InMemoryMs> data = {MakeInMemorySet()};
  const std::string cmd_line =
      "-name unused-prefix -size 128 128 -quiet -scale 1amin "
      "-niter 10 -mgain 0.8 -auto-threshold 5";

  const std::string custom_prefix = "custom-prefix-test";
  Image(cmd_line, std::move(data), custom_prefix);

  // Verify that the FITS files are created with the expected prefix and thus deletable.
  BOOST_TEST(std::filesystem::remove(custom_prefix + "-image.fits"));
  BOOST_TEST(std::filesystem::remove(custom_prefix + "-model.fits"));
  BOOST_TEST(std::filesystem::remove(custom_prefix + "-psf.fits"));
  BOOST_TEST(std::filesystem::remove(custom_prefix + "-residual.fits"));
}

BOOST_AUTO_TEST_CASE(dd_psfs_with_shared_facet_reads) {
  // Facets and direction-dependent psfs without any corrections (no facet
  // beam, no solutions). Shared reads must give the same psfs as reading the
  // data per facet, each with its peak at the centre of its psf cell.
  const std::string kPrefixes[] = {"dd-psf-per-facet-reads", "dd-psf-shared-facet-reads"};
  const std::string kCommonParameters =
      " -size 512 512 -quiet -scale 3amin -niter 10 -mgain 0.8 -gridder wgridder"
      " -dd-psf-grid 2 2 -parallel-deconvolution 256 -facet-regions " FACET_DEFINITION_FILE_4FACETS;
  for (const std::string& prefix : kPrefixes) {
    std::vector<InMemoryMs> data = {MakeInMemorySet()};
    // The facets in the region file surround this direction.
    data.front().phase_centre_ra = 125.0 * M_PI / 180.0;
    data.front().phase_centre_dec = -42.0 * M_PI / 180.0;
    const std::string shared_reads =
        prefix == "dd-psf-shared-facet-reads" ? " -shared-facet-reads" : "";
    Image("-name " + prefix + kCommonParameters + shared_reads, std::move(data));
  }

  constexpr size_t kNDdPsfs = 4;
  for (size_t i = 0; i != kNDdPsfs; ++i) {
    const std::string suffix = "-d000" + std::to_string(i) + "-psf.fits";
    const aocommon::Image reference = ReadImage(kPrefixes[0] + suffix);
    const aocommon::Image shared = ReadImage(kPrefixes[1] + suffix);
    BOOST_REQUIRE_EQUAL(shared.Size(), reference.Size());

    const float center = shared.Value(shared.Width() / 2, shared.Height() / 2);
    BOOST_CHECK_CLOSE_FRACTION(center, 1.0f, 1e-4);
    float max_abs_value = 0.0f;
    float max_difference = 0.0f;
    for (size_t pixel = 0; pixel != shared.Size(); ++pixel) {
      max_abs_value = std::max(max_abs_value, std::abs(shared[pixel]));
      max_difference = std::max(max_difference, std::abs(shared[pixel] - reference[pixel]));
    }
    BOOST_CHECK_LE(max_abs_value, 1.0f + 1e-4f);
    BOOST_CHECK_LT(max_difference, 1e-4f);

    for (const std::string& prefix : kPrefixes) std::filesystem::remove(prefix + suffix);
  }
  for (const std::string& prefix : kPrefixes) {
    for (const char* suffix :
         {"-image.fits", "-model.fits", "-psf.fits", "-residual.fits", "-dirty.fits"}) {
      std::filesystem::remove(prefix + suffix);
    }
  }
}

BOOST_AUTO_TEST_CASE(dd_psf_with_time_frequency_smearing) {
  // A point source at the centre of a direction-dependent psf cell, with its
  // visibilities smeared once, should give a dirty image that matches the psf
  // of that cell, which should also be smeared once. This should hold with
  // and without shared facet reads.
  constexpr size_t kImageSize = 512;
  const double kPixelScale = 1.0 * M_PI / (180.0 * 60.0);  // 1 arcmin
  InMemoryMs ms = MakeInMemorySet();
  // The facets in the region file surround this direction.
  ms.phase_centre_ra = 125.0 * M_PI / 180.0;
  ms.phase_centre_dec = -42.0 * M_PI / 180.0;

  // Take the direction of the first psf cell the same way that WSClean does.
  const schaapcommon::facets::Facet::InitializationData facet_data = CreateFacetInitializationData(
      kImageSize, kImageSize, kPixelScale, kPixelScale, ms.phase_centre_ra, ms.phase_centre_dec,
      0.0, 0.0, 1.2, false, 0);
  const std::shared_ptr<schaapcommon::facets::Facet> cell = CreateFacetGrid(facet_data, 2, 2)[0];
  double l;
  double m;
  aocommon::ImageCoordinates::RaDecToLM(cell->RA(), cell->Dec(), ms.phase_centre_ra,
                                        ms.phase_centre_dec, l, m);

  ObservationInfo observation_info;
  observation_info.phaseCentreRA = ms.phase_centre_ra;
  observation_info.phaseCentreDec = ms.phase_centre_dec;
  VisibilityModifier smearing;
  smearing.InitializeTimeFrequencySmearing(observation_info, l, m);
  const aocommon::BandData& band = *ms.bands.begin();
  const size_t n_polarizations = ms.polarizations.size();
  for (InMemoryRow& row : ms.rows) {
    // A long integration time makes the time smearing large enough to test.
    row.interval = 600.0;
    std::fill(row.data.begin(), row.data.end(), std::complex<float>(1.0f, 0.0f));
    MsGridderData::RotateVisibilitiesToPhaseCenter<2>(l, m, band, row.uvw.data(), row.data.data());
    smearing.ApplyTimeFrequencySmearing(row.data.data(), row.uvw.data(), row.interval, band,
                                        n_polarizations);
  }

  const std::string kCommonParameters = " -size 512 512 -quiet -scale 1amin";
  std::vector<InMemoryMs> data = {ms};
  Image("-name dd-psf-smearing-source -niter 0" + kCommonParameters, std::move(data));
  const std::string kPsfPrefixes[] = {"dd-psf-smearing-per-facet-reads",
                                      "dd-psf-smearing-shared-facet-reads"};
  for (const std::string& prefix : kPsfPrefixes) {
    data = {ms};
    const std::string shared_reads =
        prefix == "dd-psf-smearing-shared-facet-reads" ? " -shared-facet-reads" : "";
    Image("-name " + prefix +
              " -niter 1 -dd-psf-grid 2 2 -parallel-deconvolution 256"
              " -apply-time-frequency-smearing -gridder wgridder -facet-regions " +
              FACET_DEFINITION_FILE_4FACETS + shared_reads + kCommonParameters,
          std::move(data));
  }

  const aocommon::Image dirty = ReadImage("dd-psf-smearing-source-dirty.fits");
  // The source is at the centre pixel of the cell, which is also the centre
  // pixel of the psf image of that cell.
  const size_t source_x = kImageSize / 4;
  const size_t source_y = kImageSize / 4;
  const float source_flux = dirty.Value(source_x, source_y);
  BOOST_REQUIRE_GT(source_flux, 0.0f);
  for (const std::string& prefix : kPsfPrefixes) {
    const aocommon::Image psf = ReadImage(prefix + "-d0000-psf.fits");
    constexpr int kRadius = 16;
    float max_difference = 0.0f;
    for (int dy = -kRadius; dy <= kRadius; ++dy) {
      for (int dx = -kRadius; dx <= kRadius; ++dx) {
        const float dirty_value = dirty.Value(source_x + dx, source_y + dy) / source_flux;
        const float psf_value = psf.Value(psf.Width() / 2 + dx, psf.Height() / 2 + dy);
        max_difference = std::max(max_difference, std::abs(dirty_value - psf_value));
      }
    }
    BOOST_TEST_INFO(prefix);
    BOOST_CHECK_LT(max_difference, 0.01f);
  }

  for (const char* suffix :
       {"-dirty.fits", "-image.fits", "-model.fits", "-residual.fits", "-psf.fits",
        "-d0000-psf.fits", "-d0001-psf.fits", "-d0002-psf.fits", "-d0003-psf.fits"}) {
    for (const std::string& prefix : kPsfPrefixes) std::filesystem::remove(prefix + suffix);
    std::filesystem::remove(std::string("dd-psf-smearing-source") + suffix);
  }
}

BOOST_AUTO_TEST_CASE(psf_with_time_frequency_smearing_and_shared_facet_reads) {
  // With facets but without direction-dependent psfs, each facet smears the
  // psf for its own direction. Shared reads should give the same psf, and the
  // same dirty image, as reading the data per facet.
  const std::string kPrefixes[] = {"psf-smearing-per-facet-reads",
                                   "psf-smearing-shared-facet-reads"};
  for (const std::string& prefix : kPrefixes) {
    std::vector<InMemoryMs> data = {MakeInMemorySet()};
    // The facets in the region file surround this direction.
    data.front().phase_centre_ra = 125.0 * M_PI / 180.0;
    data.front().phase_centre_dec = -42.0 * M_PI / 180.0;
    // A long integration time makes the time smearing large enough to test.
    for (InMemoryRow& row : data.front().rows) row.interval = 600.0;
    const std::string shared_reads =
        prefix == "psf-smearing-shared-facet-reads" ? " -shared-facet-reads" : "";
    Image("-name " + prefix +
              " -size 512 512 -quiet -scale 1amin -niter 0 -make-psf -gridder wgridder"
              " -apply-time-frequency-smearing -facet-regions " FACET_DEFINITION_FILE_4FACETS +
              shared_reads,
          std::move(data));
  }

  for (const char* suffix : {"-psf.fits", "-dirty.fits"}) {
    const aocommon::Image reference = ReadImage(kPrefixes[0] + suffix);
    const aocommon::Image shared = ReadImage(kPrefixes[1] + suffix);
    BOOST_REQUIRE_EQUAL(shared.Size(), reference.Size());
    float max_value = 0.0f;
    float max_difference = 0.0f;
    for (size_t pixel = 0; pixel != shared.Size(); ++pixel) {
      max_value = std::max(max_value, std::abs(reference[pixel]));
      max_difference = std::max(max_difference, std::abs(shared[pixel] - reference[pixel]));
    }
    BOOST_TEST_INFO(suffix);
    BOOST_CHECK_LT(max_difference, 1e-4f * max_value);
  }

  for (const std::string& prefix : kPrefixes) {
    for (const char* suffix : {"-psf.fits", "-dirty.fits", "-image.fits"}) {
      std::filesystem::remove(prefix + suffix);
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
