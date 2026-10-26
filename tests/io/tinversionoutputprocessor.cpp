#include "../../io/inversionoutputprocessor.h"

#include <memory>
#include <string>
#include <vector>

#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/matrix2x2diag.h>
#include <aocommon/polarization.h>

#include <schaapcommon/facets/facet.h>

#include <boost/filesystem.hpp>
#include <boost/test/unit_test.hpp>

#include "../../idg/averagebeam.h"
#include "../../io/imagecaches.h"

using aocommon::Image;
using aocommon::Polarization;
using aocommon::PolarizationEnum;
using schaapcommon::facets::Facet;

namespace wsclean {

namespace {
constexpr size_t kImageSize = 64;
constexpr double kPixelScale = 0.01;
constexpr double kManualBeam = 0.05;

AverageCorrection MakeCorrection(float gain) {
  AverageCorrection correction;
  const aocommon::MC2x2FDiag gains(gain, gain);
  correction.Add<GainMode::kXX>(gains, gains, 1.0);
  return correction;
}

// Runs each test in its own temporary directory, because the processor
// writes fits files.
struct ProcessorFixture {
  ProcessorFixture()
      : original(boost::filesystem::current_path()),
        directory(boost::filesystem::temp_directory_path() /
                  boost::filesystem::unique_path("wsclean-tinversionoutputprocessor-%%%%-%%%%")),
        channel_info(4, 4) {
    boost::filesystem::create_directories(directory);
    boost::filesystem::current_path(directory);

    settings.prefixName = "test";
    settings.trimmedImageWidth = kImageSize;
    settings.trimmedImageHeight = kImageSize;
    settings.pixelScaleX = kPixelScale;
    settings.pixelScaleY = kPixelScale;
    settings.manualBeamMajorSize = kManualBeam;
    settings.manualBeamMinorSize = kManualBeam;
    settings.manualBeamPA = 0.0;

    task.operation = GriddingTask::Invert;
    task.polarization = Polarization::StokesI;
    task.image_psf = false;
    task.update_beam_info = false;
    task.is_first_inversion = false;
    task.image_count = 1;
    task.spectral_index_correction = 1.0;
    task.band_start_frequency = 140.0e6;
    task.band_end_frequency = 150.0e6;
    task.output_interval_index = 0;
    task.output_channel_index = 0;
    task.major_iteration = 0;
    task.user_l_shift = 0.0;
    task.user_m_shift = 0.0;
  }

  ~ProcessorFixture() {
    boost::filesystem::current_path(original);
    boost::filesystem::remove_all(directory);
  }

  // Initializes the cache for the current settings, like the gridding code does.
  // With has_facets, the images are stored per facet, as with facets or dd psfs.
  void InitializeCache(bool has_facets) {
    aocommon::FitsWriter writer;
    writer.SetImageDimensions(kImageSize, kImageSize, kPixelScale, kPixelScale);
    const ImageCacheRegistry::Kind kind =
        task.image_psf ? ImageCacheRegistry::Kind::kPsf : ImageCacheRegistry::Kind::kResidual;
    InitializeImageCache(WSCFitsWriter(writer), settings, kind, has_facets, cache);
  }

  bool Process(InversionOutput& output) {
    InversionOutputProcessor processor(settings, task, cache, 0.0);
    return processor.Process(output, channel_info);
  }

  static FacetInversionOutput MakeFacetOutput(std::vector<Image> images, size_t facet_index = 0,
                                              const Facet* facet = nullptr) {
    FacetInversionOutput output;
    output.facet_index = facet_index;
    output.facet = facet;
    output.images = std::move(images);
    output.image_weight = 10.0 + facet_index;
    output.normalization_factor = 20.0 + facet_index;
    output.w_grid_size = 30 + facet_index;
    output.effective_visibility_count = 40.0 + facet_index;
    return output;
  }

  // A PSF image with a peak of 4 in the centre.
  static Image MakePsf(size_t width, size_t height) {
    Image image(width, height, 0.0f);
    image[width / 2 + (height / 2) * width] = 4.0f;
    return image;
  }

  std::shared_ptr<Facet> MakeFacet(double ra_min, double ra_max) const {
    Facet::InitializationData data(kPixelScale, kPixelScale, kImageSize, kImageSize);
    std::vector<schaapcommon::facets::Coord> coords{
        {ra_max, -0.2}, {ra_min, -0.2}, {ra_min, 0.2}, {ra_max, 0.2}};
    return std::make_shared<Facet>(data, std::move(coords));
  }

  Image Load(PolarizationEnum polarization, bool is_imaginary = false) const {
    Image image(kImageSize, kImageSize);
    cache.Load(image.Data(), polarization, task.output_channel_index, is_imaginary);
    return image;
  }

  boost::filesystem::path original;
  boost::filesystem::path directory;
  Settings settings;
  GriddingTask task;
  OutputChannelInfo channel_info;
  CachedImageSet cache;
};
}  // namespace

BOOST_AUTO_TEST_SUITE(inversion_output_processor)

BOOST_FIXTURE_TEST_CASE(facet_corrections, ProcessorFixture) {
  InitializeCache(true);
  const std::shared_ptr<Facet> facet = MakeFacet(-0.1, 0.1);
  const size_t width = facet->GetTrimmedBoundingBox().Width();
  const size_t height = facet->GetTrimmedBoundingBox().Height();
  channel_info.averageFacetCorrection[3] = MakeCorrection(5.0f);
  InversionOutput output;
  // Facet 2 has a correction, facet 3 has none.
  output.facets.push_back(MakeFacetOutput({Image(width, height, 1.0f)}, 2, facet.get()));
  output.facets.back().average_correction = MakeCorrection(2.0f);
  output.facets.back().average_beam_correction = MakeCorrection(3.0f);
  output.facets.push_back(MakeFacetOutput({Image(width, height, 1.0f)}, 3, facet.get()));

  Process(output);

  BOOST_CHECK_EQUAL(channel_info.averageFacetCorrection[2].GetStokesIValue(),
                    MakeCorrection(2.0f).GetStokesIValue());
  BOOST_CHECK_EQUAL(channel_info.averageBeamFacetCorrection[2].GetStokesIValue(),
                    MakeCorrection(3.0f).GetStokesIValue());
  // A zero correction does not override the existing value.
  BOOST_CHECK_EQUAL(channel_info.averageFacetCorrection[3].GetStokesIValue(),
                    MakeCorrection(5.0f).GetStokesIValue());
  // The images are stored per facet.
  BOOST_CHECK_EQUAL(cache.GetStoredNames().size(), 2u);
}

BOOST_FIXTURE_TEST_CASE(xy_and_yx_are_combined, ProcessorFixture) {
  settings.polarizations = {Polarization::XY, Polarization::YX};
  InitializeCache(false);

  task.polarization = Polarization::XY;
  InversionOutput xy;
  xy.facets.push_back(
      MakeFacetOutput({Image(kImageSize, kImageSize, 4.0f), Image(kImageSize, kImageSize, 6.0f)}));
  Process(xy);

  task.polarization = Polarization::YX;
  InversionOutput yx;
  yx.facets.push_back(
      MakeFacetOutput({Image(kImageSize, kImageSize, 2.0f), Image(kImageSize, kImageSize, 2.0f)}));
  Process(yx);

  // Real: (XY + YX) / 2, imaginary: (XY - YX) / 2, stored as XY.
  BOOST_CHECK_CLOSE(Load(Polarization::XY, false)[0], 3.0f, 1e-5);
  BOOST_CHECK_CLOSE(Load(Polarization::XY, true)[0], 2.0f, 1e-5);
  for (const std::string& name : cache.GetStoredNames()) {
    BOOST_CHECK(name.find("YX") == std::string::npos);
  }
}

BOOST_FIXTURE_TEST_CASE(dd_psfs, ProcessorFixture) {
  task.image_psf = true;
  InitializeCache(true);
  const std::shared_ptr<Facet> outer = MakeFacet(0.1, 0.2);
  const std::shared_ptr<Facet> central = MakeFacet(-0.1, 0.1);
  const auto make_output = [&](const Facet& facet, size_t index) {
    FacetInversionOutput facet_output = MakeFacetOutput(
        {MakePsf(facet.GetTrimmedBoundingBox().Width(), facet.GetTrimmedBoundingBox().Height())},
        index, &facet);
    facet_output.average_correction = MakeCorrection(1.0f + index);
    return facet_output;
  };

  {  // Only a facet away from the centre: no beam fit for the channel.
    InversionOutput output;
    output.is_dd_psf = true;
    output.facets.push_back(make_output(*outer, 0));
    BOOST_CHECK(!Process(output));
    BOOST_CHECK_EQUAL(channel_info.beamMaj, 0.0);
    BOOST_CHECK(boost::filesystem::exists("test-d0000-psf.fits"));
    BOOST_CHECK_EQUAL(channel_info.averageDdPsfCorrection[0].GetStokesIValue(),
                      MakeCorrection(1.0f).GetStokesIValue());
    // The facet corrections are not changed by dd psfs.
    BOOST_CHECK(channel_info.averageFacetCorrection[0].IsZero());
  }

  {  // With the central facet, the beam fit is stored.
    InversionOutput output;
    output.is_dd_psf = true;
    output.facets.push_back(make_output(*outer, 0));
    output.facets.push_back(make_output(*central, 1));
    BOOST_CHECK(Process(output));
    BOOST_CHECK_EQUAL(channel_info.beamMaj, kManualBeam);
    BOOST_CHECK_EQUAL(channel_info.centralPsfIndex, 1u);
    BOOST_CHECK(boost::filesystem::exists("test-d0001-psf.fits"));
    BOOST_CHECK_EQUAL(channel_info.averageDdPsfCorrection[1].GetStokesIValue(),
                      MakeCorrection(2.0f).GetStokesIValue());
  }
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
