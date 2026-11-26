#include <boost/test/unit_test.hpp>

#include "../idg/averagebeam.h"
#include "../main/jobs/channelresetmodelcolumnsjob.h"
#include "../main/jobs/primarybeamjob.h"
#include "../main/jobs/weightgriddingjob.h"
#include "../msproviders/msdatadescription.h"
#include "../scheduling/griddingjob.h"
#include "../scheduling/griddingjobresult.h"
#include "../scheduling/jobserialization.h"

#include <aocommon/image.h>
#include <aocommon/io/serialostream.h>
#include <aocommon/io/serialistream.h>

using aocommon::SerialIStream;
using aocommon::SerialOStream;
using schaapcommon::reordering::MSSelection;

namespace wsclean {

BOOST_AUTO_TEST_SUITE(serialization)

BOOST_AUTO_TEST_CASE(empty_gridding_job) {
  GriddingJob a, b;
  a.subtractModel = true;
  b.subtractModel = false;
  // A job must have at least one facet.
  a.facets.emplace_back();
  b.facets.emplace_back();

  SerialOStream ostr;
  a.Serialize(ostr);
  BOOST_CHECK_NE(ostr.size(), 0u);

  SerialIStream istr(std::move(ostr));
  b.Unserialize(istr);
  BOOST_CHECK_EQUAL(a.subtractModel, b.subtractModel);
}

BOOST_AUTO_TEST_CASE(gridding_job) {
  GriddingJob a;
  a.operation = GriddingJob::Invert;
  a.polarization = aocommon::Polarization::XY;
  a.unique_id = 42;
  a.major_iteration = 3;
  a.user_l_shift = 0.25;
  a.user_m_shift = -0.5;
  a.spectral_index_correction = 1.5;
  a.band_start_frequency = 120.0e6;
  a.band_end_frequency = 140.0e6;
  a.image_psf = true;
  a.subtractModel = false;
  a.is_first_job = true;
  a.storeImagingWeights = false;
  a.update_beam_info = true;
  a.is_first_inversion = true;
  a.image_count = 2;
  a.facetGroupIndex = 7;
  a.output_interval_index = 5;
  a.output_channel_index = 6;
  a.output_channel_info = OutputChannelInfo(2, 3);
  a.output_channel_info.weight = 8.0;
  a.output_channel_info.beamMaj = 9.0;
  a.output_channel_info.centralPsfIndex = 2;
  a.facets.emplace_back();

  SerialOStream ostr;
  SerializeJob(a, ostr);
  SerialIStream istr(std::move(ostr));
  const std::unique_ptr<Job> job = UnserializeJob(istr);
  BOOST_REQUIRE(dynamic_cast<GriddingJob*>(job.get()));
  const GriddingJob& b = static_cast<GriddingJob&>(*job);

  BOOST_CHECK(b.operation == a.operation);
  BOOST_CHECK(b.polarization == a.polarization);
  BOOST_CHECK_EQUAL(b.unique_id, a.unique_id);
  BOOST_CHECK_EQUAL(b.major_iteration, a.major_iteration);
  BOOST_CHECK_EQUAL(b.user_l_shift, a.user_l_shift);
  BOOST_CHECK_EQUAL(b.user_m_shift, a.user_m_shift);
  BOOST_CHECK_EQUAL(b.spectral_index_correction, a.spectral_index_correction);
  BOOST_CHECK_EQUAL(b.band_start_frequency, a.band_start_frequency);
  BOOST_CHECK_EQUAL(b.band_end_frequency, a.band_end_frequency);
  BOOST_CHECK_EQUAL(b.image_psf, a.image_psf);
  BOOST_CHECK_EQUAL(b.subtractModel, a.subtractModel);
  BOOST_CHECK_EQUAL(b.is_first_job, a.is_first_job);
  BOOST_CHECK_EQUAL(b.storeImagingWeights, a.storeImagingWeights);
  BOOST_CHECK_EQUAL(b.update_beam_info, a.update_beam_info);
  BOOST_CHECK_EQUAL(b.is_first_inversion, a.is_first_inversion);
  BOOST_CHECK_EQUAL(b.image_count, a.image_count);
  BOOST_CHECK_EQUAL(b.facetGroupIndex, a.facetGroupIndex);
  BOOST_CHECK_EQUAL(b.output_interval_index, a.output_interval_index);
  BOOST_CHECK_EQUAL(b.output_channel_index, a.output_channel_index);
  BOOST_CHECK_EQUAL(b.facets.size(), a.facets.size());
  BOOST_CHECK_EQUAL(b.output_channel_info.weight, 8.0);
  BOOST_CHECK_EQUAL(b.output_channel_info.beamMaj, 9.0);
  BOOST_CHECK_EQUAL(b.output_channel_info.centralPsfIndex, 2u);
  BOOST_CHECK_EQUAL(b.output_channel_info.averageFacetCorrection.size(), 2u);
  BOOST_CHECK_EQUAL(b.output_channel_info.averageDdPsfCorrection.size(), 3u);
}

BOOST_AUTO_TEST_CASE(gridding_job_result) {
  GriddingJobResult a;
  a.unique_id = 42;
  a.start_time = 1234.5;
  a.facets.resize(2);
  a.facets[1].cache = std::make_unique<MetaDataCache>();
  a.facets[1].cache->msDataVector.push_back({1.0, 17.0, 18.0, 19.0, 20.0, 21.0});
  a.facets[0].imageWeight = 22.0;
  a.facets[1].imageWeight = 23.0;
  a.facets[0].normalizationFactor = 24.0;
  a.facets[1].normalizationFactor = 25.0;
  a.channel_info = OutputChannelInfo(2, 1);
  a.channel_info.normalizationFactor = 3.0;
  a.channel_info.psfNormalizationFactor = 4.0;
  a.channel_info.visibilityCount = 5;
  a.overrides_beam_info = true;
  a.has_channel_info = true;
  a.error = "Gridding failed";

  SerialOStream ostr;
  SerializeJobResult(a, ostr);
  SerialIStream istr(std::move(ostr));
  std::unique_ptr<JobResult> result = UnserializeJobResult(istr);
  BOOST_REQUIRE(dynamic_cast<GriddingJobResult*>(result.get()));
  GriddingJobResult& b = static_cast<GriddingJobResult&>(*result);

  BOOST_CHECK_EQUAL(b.unique_id, a.unique_id);
  BOOST_CHECK_EQUAL(b.error, a.error);
  BOOST_CHECK_EQUAL(b.start_time, a.start_time);
  BOOST_REQUIRE_EQUAL(b.facets.size(), 2u);
  BOOST_CHECK(!b.facets[0].cache);
  BOOST_REQUIRE(b.facets[1].cache);
  BOOST_REQUIRE_EQUAL(b.facets[1].cache->msDataVector.size(), 1u);
  BOOST_CHECK_EQUAL(b.facets[1].cache->msDataVector[0].max_w, 17.0);
  BOOST_CHECK_EQUAL(b.facets[0].imageWeight, 22.0);
  BOOST_CHECK_EQUAL(b.facets[1].imageWeight, 23.0);
  BOOST_CHECK_EQUAL(b.facets[0].normalizationFactor, 24.0);
  BOOST_CHECK_EQUAL(b.facets[1].normalizationFactor, 25.0);
  BOOST_CHECK_EQUAL(b.channel_info.normalizationFactor, 3.0);
  BOOST_CHECK_EQUAL(b.channel_info.psfNormalizationFactor, 4.0);
  BOOST_CHECK_EQUAL(b.channel_info.visibilityCount, 5u);
  BOOST_CHECK_EQUAL(b.channel_info.averageFacetCorrection.size(), 2u);
  BOOST_CHECK(b.overrides_beam_info);
  // has_channel_info is only used locally while merging, and is not sent.
  BOOST_CHECK(!b.has_channel_info);

  // overrides_beam_info is also transferred when false.
  a.overrides_beam_info = false;
  SerialOStream ostr2;
  a.Serialize(ostr2);
  SerialIStream istr2(std::move(ostr2));
  b.Unserialize(istr2);
  BOOST_CHECK(!b.overrides_beam_info);
}

BOOST_AUTO_TEST_CASE(channel_reset_model_columns_job) {
  std::vector<MsListItem> ms_list(1);
  ms_list[0].ms_description = MSDataDescription::ForContiguous(
      "test.ms", "DATA", "MODEL_DATA", false, schaapcommon::reordering::StorageManagerType::Default,
      {}, {}, aocommon::Polarization::StokesI, true);
  ms_list[0].ms_index = 3;
  ChannelResetModelColumnsJob a(JobDistribution::OnMainNode(), std::move(ms_list));
  a.unique_id = 7;

  SerialOStream ostr;
  SerializeJob(a, ostr);
  SerialIStream istr(std::move(ostr));
  const std::unique_ptr<Job> job = UnserializeJob(istr);
  BOOST_REQUIRE(dynamic_cast<ChannelResetModelColumnsJob*>(job.get()));
  BOOST_CHECK_EQUAL(job->unique_id, 7u);
}

BOOST_AUTO_TEST_CASE(weight_gridding_job) {
  std::vector<MsListItem> ms_items(1);
  ms_items[0].ms_description = MSDataDescription::ForContiguous(
      "test.ms", "DATA", "MODEL_DATA", false, schaapcommon::reordering::StorageManagerType::Default,
      {}, {}, aocommon::Polarization::StokesI, true);
  ImageWeightsLayout layout;
  layout.weight_mode = WeightMode::Briggs(0.5);
  layout.image_width = 64;
  layout.image_height = 32;
  WeightGriddingJob a(JobDistribution::OnMainNode(), std::move(ms_items), layout);
  a.unique_id = 7;

  SerialOStream ostr;
  SerializeJob(a, ostr);
  SerialIStream istr(std::move(ostr));
  const std::unique_ptr<Job> job = UnserializeJob(istr);
  BOOST_REQUIRE(dynamic_cast<WeightGriddingJob*>(job.get()));
  BOOST_CHECK_EQUAL(job->unique_id, 7u);

  WeightGriddingJobResult result;
  result.unique_id = 7;
  result.weights = std::make_unique<ImageWeights>(layout);
  SerialOStream result_ostr;
  SerializeJobResult(result, result_ostr);
  SerialIStream result_istr(std::move(result_ostr));
  const std::unique_ptr<JobResult> received = UnserializeJobResult(result_istr);
  const auto* received_result = dynamic_cast<WeightGriddingJobResult*>(received.get());
  BOOST_REQUIRE(received_result);
  BOOST_REQUIRE(received_result->weights);
  BOOST_CHECK_EQUAL(received_result->weights->Width(), 64u);
  BOOST_CHECK(received_result->weights->GetWeightMode() == layout.weight_mode);
}

BOOST_AUTO_TEST_CASE(reorder_piece_job) {
  MSSelection selection;
  selection.SetChannelRange(3, 9);
  selection.SetInterval(2, 7);
  // A VectorMap is indexed by data_desc_id: Size() is the highest id + 1, and it
  // may contain empty gaps, which are value-initialized entries. The second map
  // has such a gap at index 1, which unserialization must read back by position.
  std::vector<aocommon::VectorMap<schaapcommon::reordering::ChannelRange>> channels(2);
  channels[0].AlwaysEmplace(0u, schaapcommon::reordering::ChannelRange{0u, 10u, 20u});
  channels[1].AlwaysEmplace(0u, schaapcommon::reordering::ChannelRange{0u, 30u, 40u});
  channels[1].AlwaysEmplace(2u, schaapcommon::reordering::ChannelRange{2u, 50u, 60u});
  ReorderPieceJob a(JobDistribution::ByChannel(1), 2, {1, 3}, channels, selection, true, 5);
  a.unique_id = 8;

  SerialOStream ostr;
  SerializeJob(a, ostr);
  SerialIStream istr(std::move(ostr));
  const std::unique_ptr<Job> job = UnserializeJob(istr);
  BOOST_REQUIRE(dynamic_cast<ReorderPieceJob*>(job.get()));
  const ReorderPieceJob& b = static_cast<ReorderPieceJob&>(*job);
  BOOST_CHECK_EQUAL(b.unique_id, 8u);
  BOOST_CHECK_EQUAL(b.MsIndex(), 2u);
  BOOST_CHECK_EQUAL(b.PieceIndex(), 5u);
  BOOST_CHECK(b.OutputChannels() == std::vector<size_t>({1, 3}));
  BOOST_CHECK_EQUAL(b.Selection().ChannelRangeStart(), 3u);
  BOOST_CHECK_EQUAL(b.Selection().ChannelRangeEnd(), 9u);
  BOOST_CHECK_EQUAL(b.Selection().IntervalStart(), 2u);
  BOOST_CHECK_EQUAL(b.Selection().IntervalEnd(), 7u);
  BOOST_REQUIRE_EQUAL(b.Channels().size(), 2u);
  BOOST_REQUIRE_EQUAL(b.Channels()[0].Size(), 1u);
  const schaapcommon::reordering::ChannelRange& b_range = b.Channels()[0][0];
  BOOST_CHECK_EQUAL(b_range.data_desc_id, 0u);
  BOOST_CHECK_EQUAL(b_range.start, 10u);
  BOOST_CHECK_EQUAL(b_range.end, 20u);
  BOOST_REQUIRE_EQUAL(b.Channels()[1].Size(), 3u);
  const schaapcommon::reordering::ChannelRange& b_range2 = b.Channels()[1][0];
  BOOST_CHECK_EQUAL(b_range2.data_desc_id, 0u);
  BOOST_CHECK_EQUAL(b_range2.start, 30u);
  BOOST_CHECK_EQUAL(b_range2.end, 40u);
  // Index 1 of the second map is the empty gap.
  const schaapcommon::reordering::ChannelRange& b_range3 = b.Channels()[1][2];
  BOOST_CHECK_EQUAL(b_range3.data_desc_id, 2u);
  BOOST_CHECK_EQUAL(b_range3.start, 50u);
  BOOST_CHECK_EQUAL(b_range3.end, 60u);
}

BOOST_AUTO_TEST_CASE(imaging_table_entry) {
  ImagingTableEntry a;
  a.index = 3;
  a.lowestFrequency = 100.0e6;
  a.highestFrequency = 110.0e6;
  a.bandStartFrequency = 99.0e6;
  a.bandEndFrequency = 111.0e6;
  a.siCorrection = 0.5;
  a.inputChannelCount = 12;
  a.polarization = aocommon::Polarization::YX;
  a.facetGroupIndex = 4;
  a.facetIndex = 5;
  a.isDdPsf = true;
  a.centreShiftX = -7;
  a.centreShiftY = 8;
  a.outputChannelIndex = 9;
  a.outputIntervalIndex = 10;
  a.part_index_per_ms = {11, 12};
  a.squaredDeconvolutionIndex = 13;
  a.joinedGroupIndex = 14;
  a.imageCount = 2;
  a.tmpFilePrefix = "prefix";
  a.imageWeight = 15.0;
  a.normalizationFactor = 16.0;

  SerialOStream ostr;
  a.Serialize(ostr);
  SerialIStream istr(std::move(ostr));
  ImagingTableEntry b;
  b.Unserialize(istr);

  BOOST_CHECK_EQUAL(b.index, a.index);
  BOOST_CHECK_EQUAL(b.lowestFrequency, a.lowestFrequency);
  BOOST_CHECK_EQUAL(b.highestFrequency, a.highestFrequency);
  BOOST_CHECK_EQUAL(b.bandStartFrequency, a.bandStartFrequency);
  BOOST_CHECK_EQUAL(b.bandEndFrequency, a.bandEndFrequency);
  BOOST_CHECK_EQUAL(b.siCorrection, a.siCorrection);
  BOOST_CHECK_EQUAL(b.inputChannelCount, a.inputChannelCount);
  BOOST_CHECK(b.polarization == a.polarization);
  BOOST_CHECK_EQUAL(b.facetGroupIndex, a.facetGroupIndex);
  BOOST_CHECK_EQUAL(b.facetIndex, a.facetIndex);
  BOOST_CHECK(!b.facet);
  BOOST_CHECK_EQUAL(b.isDdPsf, a.isDdPsf);
  BOOST_CHECK_EQUAL(b.centreShiftX, a.centreShiftX);
  BOOST_CHECK_EQUAL(b.centreShiftY, a.centreShiftY);
  BOOST_CHECK_EQUAL(b.outputChannelIndex, a.outputChannelIndex);
  BOOST_CHECK_EQUAL(b.outputIntervalIndex, a.outputIntervalIndex);
  BOOST_CHECK(b.part_index_per_ms == a.part_index_per_ms);
  BOOST_CHECK_EQUAL(b.squaredDeconvolutionIndex, a.squaredDeconvolutionIndex);
  BOOST_CHECK_EQUAL(b.joinedGroupIndex, a.joinedGroupIndex);
  BOOST_CHECK_EQUAL(b.imageCount, a.imageCount);
  BOOST_CHECK_EQUAL(b.tmpFilePrefix, a.tmpFilePrefix);
  BOOST_CHECK_EQUAL(b.imageWeight, a.imageWeight);
  BOOST_CHECK_EQUAL(b.normalizationFactor, a.normalizationFactor);
}

BOOST_AUTO_TEST_CASE(primary_beam_job) {
  ImagingTableEntry entry;
  entry.outputChannelIndex = 3;
  entry.bandStartFrequency = 99.0e6;
  std::vector<MsListItem> ms_list(1);
  ms_list[0].ms_description = MSDataDescription::ForContiguous(
      "test.ms", "DATA", "MODEL_DATA", false, schaapcommon::reordering::StorageManagerType::Default,
      {}, {}, aocommon::Polarization::StokesI, true);
  ImageWeightsLayout layout;
  layout.weight_mode = WeightMode::Briggs(0.5);
  layout.image_width = 64;
  layout.image_height = 32;
  ObservationInfo observation_info;
  observation_info.phaseCentreRA = 1.5;
  PrimaryBeamJob a(JobDistribution::OnMainNode(), entry, std::move(ms_list),
                   std::make_shared<ImageWeights>(layout), observation_info, 0.25, -0.5);
  a.unique_id = 7;

  SerialOStream ostr;
  SerializeJob(a, ostr);
  SerialIStream istr(std::move(ostr));
  const std::unique_ptr<Job> job = UnserializeJob(istr);
  BOOST_REQUIRE(dynamic_cast<PrimaryBeamJob*>(job.get()));
  BOOST_CHECK_EQUAL(job->unique_id, 7u);

  // Without weights, as for a unitary beam.
  PrimaryBeamJob b(JobDistribution::OnMainNode(), entry, {}, nullptr, observation_info, 0.0, 0.0);
  SerialOStream ostr_b;
  SerializeJob(b, ostr_b);
  SerialIStream istr_b(std::move(ostr_b));
  BOOST_REQUIRE(dynamic_cast<PrimaryBeamJob*>(UnserializeJob(istr_b).get()));

  PrimaryBeamJobResult result;
  result.unique_id = 7;
  SerialOStream result_ostr;
  SerializeJobResult(result, result_ostr);
  SerialIStream result_istr(std::move(result_ostr));
  BOOST_CHECK(dynamic_cast<PrimaryBeamJobResult*>(UnserializeJobResult(result_istr).get()));
}

BOOST_AUTO_TEST_CASE(image_weights) {
  ImageWeights weightsA(WeightMode::Briggs(0.5), 1024, 2048, 0.01, 0.01, false, 1.0);
  weightsA.SetAllValues(3.14);

  SerialOStream ostr;
  weightsA.Serialize(ostr);
  BOOST_CHECK_NE(ostr.size(), 0u);

  ImageWeights weightsB;
  SerialIStream istr(std::move(ostr));
  weightsB.Unserialize(istr);
  BOOST_CHECK_EQUAL(weightsA.Width(), weightsB.Width());
  BOOST_CHECK_EQUAL(weightsA.Height(), weightsB.Height());
  BOOST_CHECK(weightsA.GetWeightMode() == weightsB.GetWeightMode());

  std::vector<double> gridA(weightsA.Width() * weightsA.Height()),
      gridB(weightsB.Width() * weightsB.Height());
  weightsA.GetGrid(gridA.data());
  weightsB.GetGrid(gridB.data());
  BOOST_CHECK_EQUAL_COLLECTIONS(gridA.begin(), gridA.end(), gridB.begin(), gridB.end());
}

BOOST_AUTO_TEST_CASE(gridded_image_weights) {
  // Tests weights in only some cells, as in real data, and no weights at all.
  for (const bool is_empty : {false, true}) {
    ImageWeights a(WeightMode::Briggs(0.5), 64, 32, 0.01, 0.01, false, 1.0);
    if (!is_empty) {
      a.Grid(10.0, 5.0, 2.0);
      a.Grid(-20.0, 3.0, 1.5);
      a.Grid(5.0, 0.0, 4.0);
    }

    SerialOStream ostr;
    a.Serialize(ostr);
    ImageWeights b;
    SerialIStream istr(std::move(ostr));
    b.Unserialize(istr);

    std::vector<double> grid_a(a.Width() * a.Height());
    std::vector<double> grid_b(b.Width() * b.Height());
    a.GetGrid(grid_a.data());
    b.GetGrid(grid_b.data());
    BOOST_CHECK(grid_a == grid_b);

    // Briggs weighting also uses the sum of the weights.
    if (!is_empty) {
      a.FinishGridding();
      b.FinishGridding();
      BOOST_CHECK_EQUAL(a.GetWeight(10.0, 5.0), b.GetWeight(10.0, 5.0));
    }
  }
}

BOOST_AUTO_TEST_CASE(msselection) {
  MSSelection a;
  a.SetBandId(3);
  a.SetChannelRange(4, 5);
  a.SetEvenOrOddTimesteps(MSSelection::kEvenTimesteps);
  a.SetFieldIds(std::vector<size_t>{6, 7});
  a.SetInterval(8, 9);
  a.SetMaxUVWInM(11);
  a.SetMinUVWInM(10);

  SerialOStream ostr;
  a.Serialize(ostr);
  BOOST_CHECK_NE(ostr.size(), 0u);

  MSSelection b;
  SerialIStream istr(std::move(ostr));
  b.Unserialize(istr);
  BOOST_CHECK_EQUAL_COLLECTIONS(a.FieldIds().begin(), a.FieldIds().end(), b.FieldIds().begin(),
                                b.FieldIds().end());
  BOOST_CHECK_EQUAL(a.BandId(), b.BandId());
  BOOST_CHECK_EQUAL(a.ChannelRangeStart(), b.ChannelRangeStart());
  BOOST_CHECK_EQUAL(a.ChannelRangeEnd(), b.ChannelRangeEnd());
  BOOST_CHECK_EQUAL(a.EvenOrOddTimesteps(), b.EvenOrOddTimesteps());
  BOOST_CHECK_EQUAL(a.IntervalStart(), b.IntervalStart());
  BOOST_CHECK_EQUAL(a.IntervalEnd(), b.IntervalEnd());
  BOOST_CHECK_EQUAL(a.MaxUVWInM(), b.MaxUVWInM());
  BOOST_CHECK_EQUAL(a.MinUVWInM(), b.MinUVWInM());
}

BOOST_AUTO_TEST_CASE(image) {
  aocommon::Image a(12, 13);
  for (size_t i = 0; i != 12 * 13; ++i) a[i] = i + 1;

  SerialOStream ostr;
  a.Serialize(ostr);
  BOOST_CHECK_NE(ostr.size(), 0u);

  aocommon::Image b;
  SerialIStream istr(std::move(ostr));
  b.Unserialize(istr);
  BOOST_CHECK_EQUAL(a.Width(), b.Width());
  BOOST_CHECK_EQUAL(a.Height(), b.Height());
  BOOST_CHECK_EQUAL_COLLECTIONS(a.begin(), a.end(), b.begin(), b.end());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
