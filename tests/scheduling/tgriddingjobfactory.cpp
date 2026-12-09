#include "../../scheduling/griddingjobfactory.h"
#include "../../io/imageweightcache.h"

#include <boost/test/unit_test.hpp>

#include <schaapcommon/facets/facet.h>

#include "../../idg/averagebeam.h"

using schaapcommon::facets::Facet;
using schaapcommon::reordering::MSSelection;

namespace wsclean {

namespace {
constexpr double kPixelScale = 0.0042;
constexpr size_t kImageSize = 142;
constexpr float kImageValue = 1.42;
constexpr double kLShift = 0.42;
constexpr double kMShift = 0.1;
constexpr bool kCombineFacets = true;
constexpr bool kIsFirstJob = true;
constexpr bool kIsFirstInversion = true;

std::shared_ptr<Facet> CreateFacet() {
  Facet::InitializationData initialization_data{kPixelScale, kPixelScale, kImageSize, kImageSize};
  schaapcommon::facets::BoundingBox box;
  return std::make_shared<Facet>(initialization_data, box);
}

struct FactoryFixture {
  FactoryFixture()
      : settings(),
        global_selection(),
        ms_bands(),
        ms_helper(settings, global_selection, ms_bands),
        observation_info{42.0, 6.0, "test_name", "test_observer", "test_field"},
        info_per_channel(1),
        image_weight_cache(WeightMode(WeightClass::Natural), kImageSize, kImageSize, kPixelScale,
                           kPixelScale, 0.0, 1.0, 0.0, 0, false),
        group(2),
        average_beams(group.size()),
        average_beam_pointers(group.size()),
        model_images(group.size()),
        metadata_cache_pointers(group.size()),
        factory(ms_helper, settings, observation_info, kLShift, kMShift, group.size(),
                &info_per_channel) {
    settings.pixel_scale_x = kPixelScale;
    settings.pixel_scale_y = kPixelScale;
    settings.write_imaging_weight_spectrum_column = true;

    // Create two entries with identical facet group index:
    group[0] = std::make_shared<ImagingTableEntry>();
    group[0]->index = 0;
    group[0]->polarization = aocommon::PolarizationEnum::LR;
    group[0]->facetIndex = 4;
    group[0]->facetGroupIndex = 42;
    group[0]->centreShiftX = 10;
    group[0]->centreShiftY = 20;
    group[0]->facet = CreateFacet();

    group[1] = std::make_shared<ImagingTableEntry>();
    group[1]->index = 1;
    group[1]->polarization = aocommon::PolarizationEnum::XY;
    group[1]->facetIndex = 2;
    group[1]->facetGroupIndex = group[0]->facetGroupIndex;
    group[1]->centreShiftX = 30;
    group[1]->centreShiftY = 40;
    group[1]->facet = CreateFacet();

    for (size_t index = 0; index < group.size(); ++index) {
      // Create meta data cache for each entry.
      ImagingTableEntry entry;
      entry.index = index;
      auto cache = std::make_unique<MetaDataCache>();
      metadata_cache_pointers[index] = cache.get();
      factory.SetMetaDataCacheEntry(*group[index], std::move(cache));

      // Create an AverageBeam object for each entry.
      average_beams[index] = std::make_unique<AverageBeam>();
      average_beam_pointers[index] = average_beams[index].get();

      model_images[index].emplace_back(kImageSize, kImageSize, kImageValue + index);
    }
  }

  /// Performs common checks for the main job fields.
  void CheckCommonJobData(const GriddingJob& job, const ImagingTableEntry& entry) const {
    BOOST_TEST(job.polarization == entry.polarization);
    BOOST_TEST(job.imageWeights);
    BOOST_TEST(job.msList.empty());
    BOOST_CHECK(job.observationInfo == observation_info);
    BOOST_TEST(job.facetGroupIndex == entry.facetGroupIndex);
  }

  /// Performs common checks for facet data in a job.
  void CheckCommonFacetData(const GriddingJob::FacetData& facet_data,
                            const ImagingTableEntry& entry) const {
    BOOST_TEST(facet_data.index == entry.facetIndex);
    BOOST_CHECK_CLOSE(facet_data.l_shift, kLShift - entry.centreShiftX * kPixelScale, 1.0e-7);
    BOOST_CHECK_CLOSE(facet_data.m_shift, kMShift + entry.centreShiftY * kPixelScale, 1.0e-7);
    BOOST_TEST(facet_data.cache.get() == metadata_cache_pointers[entry.index]);
    BOOST_TEST(facet_data.facet == entry.facet);
  }

  void CheckPsfJob(const GriddingJob& job, ImagingTable::Group group, bool is_first_job) const {
    CheckCommonJobData(job, *group.front());
    BOOST_TEST(job.operation == GriddingJob::Invert);
    BOOST_TEST(job.image_psf == true);
    BOOST_TEST(job.subtractModel == false);
    BOOST_TEST(job.is_first_job == is_first_job);
    BOOST_TEST(job.storeImagingWeights == settings.write_imaging_weight_spectrum_column);

    BOOST_REQUIRE(job.facets.size() == group.size());
    for (size_t i = 0; i < group.size(); ++i) {
      const GriddingJob::FacetData& facet_data = job.facets[i];
      CheckCommonFacetData(facet_data, *group[i]);
      BOOST_TEST(facet_data.modelImages.empty());
      BOOST_TEST(!facet_data.averageBeam);
    }
  };

  void CheckInvertJob(const GriddingJob& job, ImagingTable::Group group, bool is_first_job) const {
    CheckCommonJobData(job, *group.front());
    BOOST_TEST(job.operation == GriddingJob::Invert);
    BOOST_TEST(job.image_psf == false);
    BOOST_TEST(job.subtractModel == false);
    BOOST_TEST(job.is_first_job == is_first_job);
    BOOST_TEST(job.storeImagingWeights == settings.write_imaging_weight_spectrum_column);

    BOOST_TEST_REQUIRE(job.facets.size() == group.size());
    for (size_t i = 0; i < group.size(); ++i) {
      const GriddingJob::FacetData& facet_data = job.facets[i];
      CheckCommonFacetData(facet_data, *group[i]);
      BOOST_TEST(facet_data.modelImages.empty());
      BOOST_TEST(facet_data.averageBeam.get() == average_beam_pointers[group[i]->index]);
    }
  }

  void CheckPredictJob(const GriddingJob& job, ImagingTable::Group group) const {
    CheckCommonJobData(job, *group.front());
    BOOST_TEST(job.operation == GriddingJob::Predict);
    BOOST_TEST(!job.is_first_job);

    BOOST_TEST_REQUIRE(job.facets.size() == group.size());
    for (size_t i = 0; i < group.size(); ++i) {
      const GriddingJob::FacetData& facet_data = job.facets[i];
      CheckCommonFacetData(facet_data, *group[i]);
      const size_t entry_index = group[i]->index;
      BOOST_TEST(facet_data.modelImages == model_images[entry_index]);
      BOOST_TEST(facet_data.averageBeam.get() == average_beam_pointers[entry_index]);
    }
  }

  // For initializing the Initializer.
  Settings settings;
  MSSelection global_selection;
  std::vector<aocommon::MultiBandData> ms_bands;

  // For initializing a GriddingJobFactory:
  MsHelper ms_helper;
  ObservationInfo observation_info;

  std::vector<OutputChannelInfo> info_per_channel;

  // Data for the Create* calls in the tests.
  ImageWeightCache image_weight_cache;

  ImagingTable::Group group;

  std::vector<std::unique_ptr<AverageBeam>> average_beams;
  std::vector<AverageBeam*> average_beam_pointers;

  std::vector<std::vector<aocommon::Image>> model_images;

  // Gets pointers to the cache items in the factory.
  std::vector<MetaDataCache*> metadata_cache_pointers;

  // The factory object, which is the object under test.
  GriddingJobFactory factory;
};
}  // namespace

BOOST_AUTO_TEST_SUITE(gridding_job_factory)

BOOST_FIXTURE_TEST_CASE(get_meta_data_cache, FactoryFixture) {
  BOOST_REQUIRE(factory.GetMetaDataCache().size() == group.size());
  for (size_t i = 0; i < group.size(); ++i) {
    BOOST_TEST(factory.GetMetaDataCache()[i].get() == metadata_cache_pointers[i]);
  }
}

BOOST_FIXTURE_TEST_CASE(psf_separate_jobs, FactoryFixture) {
  const std::vector<GriddingJob> separate_jobs =
      factory.CreatePsfJobs(group, image_weight_cache, !kCombineFacets, kIsFirstJob, 0);

  BOOST_REQUIRE(separate_jobs.size() == group.size());
  CheckPsfJob(separate_jobs[0], {group[0]}, kIsFirstJob);
  CheckPsfJob(separate_jobs[1], {group[1]}, !kIsFirstJob);
}

BOOST_FIXTURE_TEST_CASE(psf_combined_facets, FactoryFixture) {
  const std::vector<GriddingJob> combined_jobs =
      factory.CreatePsfJobs(group, image_weight_cache, kCombineFacets, kIsFirstJob, 0);

  BOOST_REQUIRE(combined_jobs.size() == 1);
  CheckPsfJob(combined_jobs[0], group, kIsFirstJob);
}

BOOST_FIXTURE_TEST_CASE(invert_separate_jobs, FactoryFixture) {
  const std::vector<GriddingJob> separate_jobs =
      factory.CreateInvertJobs(group, image_weight_cache, !kCombineFacets, kIsFirstJob,
                               kIsFirstInversion, std::move(average_beams), 0, false);

  BOOST_REQUIRE(separate_jobs.size() == group.size());
  CheckInvertJob(separate_jobs[0], {group[0]}, kIsFirstJob);
  CheckInvertJob(separate_jobs[1], {group[1]}, !kIsFirstJob);
}

BOOST_FIXTURE_TEST_CASE(invert_combined_facets, FactoryFixture) {
  const std::vector<GriddingJob> combined_jobs =
      factory.CreateInvertJobs(group, image_weight_cache, kCombineFacets, kIsFirstJob,
                               kIsFirstInversion, std::move(average_beams), 0, false);

  BOOST_REQUIRE(combined_jobs.size() == 1);
  CheckInvertJob(combined_jobs[0], group, kIsFirstJob);
}

BOOST_FIXTURE_TEST_CASE(predict_separate_jobs, FactoryFixture) {
  const std::vector<GriddingJob> separate_jobs = factory.CreatePredictJobs(
      group, image_weight_cache, !kCombineFacets,
      std::vector<std::vector<aocommon::Image>>{model_images}, std::move(average_beams), 0);

  BOOST_REQUIRE(separate_jobs.size() == group.size());
  CheckPredictJob(separate_jobs[0], {group[0]});
  CheckPredictJob(separate_jobs[1], {group[1]});
}

BOOST_FIXTURE_TEST_CASE(predict_combined_facets, FactoryFixture) {
  const std::vector<GriddingJob> combined_jobs = factory.CreatePredictJobs(
      group, image_weight_cache, kCombineFacets,
      std::vector<std::vector<aocommon::Image>>{model_images}, std::move(average_beams), 0);

  BOOST_REQUIRE(combined_jobs.size() == 1);
  CheckPredictJob(combined_jobs[0], group);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
