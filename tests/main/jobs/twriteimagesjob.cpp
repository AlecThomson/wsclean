#include "../../../main/jobs/writeimagesjob.h"

#include <optional>
#include <string>
#include <vector>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

#include <boost/test/unit_test.hpp>

#include "../../../io/cachedimageset.h"
#include "../../../main/settings.h"
#include "../../../scheduling/threadedscheduler.h"
#include "../../../structures/imagingtableentry.h"
#include "../../../structures/observationinfo.h"
#include "../../../structures/outputchannelinfo.h"

using aocommon::Polarization;

namespace wsclean {

namespace {
constexpr size_t kWidth = 8;
constexpr size_t kHeight = 6;
constexpr size_t kMajorIteration = 1;

aocommon::Image ReadImage(const std::string& filename) {
  aocommon::FitsReader reader(filename);
  aocommon::Image image(reader.ImageWidth(), reader.ImageHeight());
  reader.Read(image.Data());
  return image;
}
}  // namespace

BOOST_AUTO_TEST_SUITE(write_images_job)

BOOST_AUTO_TEST_CASE(yx_is_written_as_imaginary_xy) {
  Settings settings;
  settings.prefix_name = "twriteimagesjob";
  settings.trimmed_image_width = kWidth;
  settings.trimmed_image_height = kHeight;
  settings.pixel_scale_x = 1e-3;
  settings.pixel_scale_y = 1e-3;
  settings.polarizations = {Polarization::XY, Polarization::YX};
  settings.thread_count = 1;

  ImagingTableEntry xy_entry;
  xy_entry.polarization = Polarization::XY;
  xy_entry.imageCount = 2;
  ImagingTableEntry yx_entry;
  yx_entry.polarization = Polarization::YX;
  yx_entry.imageCount = 0;

  aocommon::FitsWriter fits_writer;
  fits_writer.SetImageDimensions(kWidth, kHeight, 0.0, 0.5, 1e-3, 1e-3);
  CachedImageSet model_images;
  model_images.Initialize(fits_writer, 2, 1, 0, "twriteimagesjob-cache");
  const aocommon::Image real_part(kWidth, kHeight, 1.0f);
  const aocommon::Image imaginary_part(kWidth, kHeight, 2.0f);
  model_images.Store(real_part, Polarization::XY, 0, false);
  model_images.Store(imaginary_part, Polarization::XY, 0, true);

  const std::optional<radler::Radler> no_deconvolution;
  const ObservationInfo observation_info;
  const std::vector<OutputChannelInfo> info_per_channel(1);
  const WSCFitsWriterFactory writer_factory(settings, no_deconvolution, observation_info, 0.0, 0.0,
                                            0, info_per_channel, 0.0);

  ThreadedScheduler scheduler(1, settings);
  scheduler.Run(WriteImagesJob(WriteImagesJob::Kind::kModel, {&xy_entry, &yx_entry}, model_images,
                               kMajorIteration, writer_factory),
                [](EmptyJobResult&) {});
  scheduler.Finish();

  const aocommon::Image xy = ReadImage("twriteimagesjob-XY-model.fits");
  BOOST_CHECK_EQUAL_COLLECTIONS(xy.begin(), xy.end(), real_part.begin(), real_part.end());
  const aocommon::Image xy_imaginary = ReadImage("twriteimagesjob-XYi-model.fits");
  BOOST_CHECK_EQUAL_COLLECTIONS(xy_imaginary.begin(), xy_imaginary.end(), imaginary_part.begin(),
                                imaginary_part.end());
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace wsclean
