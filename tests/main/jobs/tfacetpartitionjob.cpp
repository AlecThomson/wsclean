#include "../../../main/jobs/facetpartitionjob.h"

#include <cmath>
#include <complex>
#include <memory>
#include <vector>

#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include <schaapcommon/facets/facetimage.h>

#include <boost/test/unit_test.hpp>

#include "../../../gridding/gainmode.h"
#include "../../../io/cachedimageset.h"
#include "../../../main/settings.h"
#include "../../../scheduling/threadedscheduler.h"
#include "../../../structures/facetutil.h"
#include "../../../structures/outputchannelinfo.h"

namespace wsclean {

namespace {

constexpr size_t kWidth = 64;
constexpr size_t kHeight = 48;
constexpr double kPixelScale = 1.0e-3;
constexpr size_t kNFacets = 2;
const aocommon::PolarizationEnum kPolarization = aocommon::Polarization::StokesI;

struct PartitionFixture {
  PartitionFixture() {
    settings.trimmed_image_width = kWidth;
    settings.trimmed_image_height = kHeight;
    settings.thread_count = 1;

    const schaapcommon::facets::Facet::InitializationData facet_data =
        CreateFacetInitializationData(kWidth, kHeight, kPixelScale, kPixelScale, 0.0, 0.5, 0.0, 0.0,
                                      1.0, false, 0);
    facets = CreateFacetGrid(facet_data, kNFacets, 1);

    ImagingTable::Group group;
    for (size_t i = 0; i != facets.size(); ++i) {
      auto entry = std::make_shared<ImagingTableEntry>();
      entry->facetIndex = i;
      entry->facet = facets[i];
      entry->polarization = kPolarization;
      entry->outputChannelIndex = 0;
      entry->imageCount = 1;
      group.push_back(std::move(entry));
    }
    facet_groups.push_back(std::move(group));

    aocommon::FitsWriter writer;
    writer.SetImageDimensions(kWidth, kHeight, 0.0, 0.5, kPixelScale, kPixelScale);
    model_images.Initialize(writer, 1, 1, facets.size(), "tfacetpartitionjob-model");

    for (size_t i = 0; i != full_image.Size(); ++i) full_image[i] = static_cast<float>(i);
    model_images.Store(full_image, kPolarization, 0, false);
  }

  // Loads all facet images from the cache and adds them into one full image.
  aocommon::Image Reassemble() const {
    aocommon::Image result(kWidth, kHeight, 0.0f);
    schaapcommon::facets::FacetImage facet_image(kWidth, kHeight, 1);
    for (size_t i = 0; i != facets.size(); ++i) {
      facet_image.SetFacet(*facets[i], true);
      model_images.LoadFacet(facet_image.Data(0), kPolarization, 0, i, facets[i].get(), false);
      facet_image.AddToImage({result.Data()});
    }
    return result;
  }

  Settings settings;
  std::vector<std::shared_ptr<schaapcommon::facets::Facet>> facets;
  ImagingTable::Groups facet_groups;
  CachedImageSet model_images;
  aocommon::Image full_image{kWidth, kHeight};
  std::vector<OutputChannelInfo> info_per_channel{OutputChannelInfo(kNFacets)};
};

}  // namespace

BOOST_AUTO_TEST_SUITE(facet_partition_job)

BOOST_FIXTURE_TEST_CASE(partition_without_corrections, PartitionFixture) {
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kQuiet);
  PartitionModelIntoFacets(settings, facet_groups, model_images, nullptr);
  const aocommon::Image reassembled = Reassemble();
  BOOST_CHECK_EQUAL_COLLECTIONS(reassembled.begin(), reassembled.end(), full_image.begin(),
                                full_image.end());
}

BOOST_FIXTURE_TEST_CASE(run_job_undoes_facet_corrections, PartitionFixture) {
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kQuiet);
  settings.apply_facet_beam = true;
  for (AverageCorrection& correction : info_per_channel[0].averageFacetCorrection) {
    const aocommon::MC2x2FDiag gain(std::complex<float>(2.0f, 0.0f),
                                    std::complex<float>(2.0f, 0.0f));
    correction.Add<GainMode::kTrace>(gain, gain, 1.0);
  }
  const double factor =
      1.0 / std::sqrt(info_per_channel[0].averageFacetCorrection[0].GetStokesIValue());
  BOOST_REQUIRE(factor != 1.0);

  ThreadedScheduler scheduler(1, settings);
  bool finished = false;
  scheduler.Run(FacetPartitionJob(facet_groups, model_images, info_per_channel),
                [&](EmptyJobResult&) { finished = true; });
  scheduler.Finish();
  BOOST_REQUIRE(finished);

  const aocommon::Image reassembled = Reassemble();
  for (size_t i = 0; i != full_image.Size(); ++i) {
    BOOST_CHECK_CLOSE_FRACTION(reassembled[i], full_image[i] * factor, 1e-6);
  }
}

BOOST_FIXTURE_TEST_CASE(corrections_are_not_undone_without_channel_info, PartitionFixture) {
  aocommon::Logger::SetVerbosity(aocommon::LogVerbosityLevel::kQuiet);
  // When only predicting, the model images are not flat-noise images.
  settings.apply_facet_beam = true;
  PartitionModelIntoFacets(settings, facet_groups, model_images, nullptr);
  const aocommon::Image reassembled = Reassemble();
  BOOST_CHECK_EQUAL_COLLECTIONS(reassembled.begin(), reassembled.end(), full_image.begin(),
                                full_image.end());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
