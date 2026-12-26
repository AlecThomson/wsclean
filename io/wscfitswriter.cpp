#include "wscfitswriter.h"

#include <wscversion.h>

#include "fitsiomutex.h"
#include "imagefilename.h"

#include <aocommon/fits/fitsreader.h>

#include <schaapcommon/math/restoreimage.h>

#include "../math/polarizationframe.h"
#include "../math/renderer.h"

#include "../model/bbsmodel.h"

#include "../gridding/msgridder.h"

namespace wsclean {

WSCFitsWriter::WSCFitsWriter(double band_start_frequency, double band_end_frequency,
                             size_t output_channel_index, size_t output_interval_index,
                             aocommon::Polarization polarization, bool is_imaginary,
                             const Settings& settings,
                             const std::optional<radler::Radler>& deconvolution,
                             const ObservationInfo& observation_info, double l_shift,
                             double m_shift, size_t major_iteration,
                             const std::string& command_line, const OutputChannelInfo& channel_info,
                             bool is_model, double start_time) {
  _filenamePrefix = ImageFilename::GetPrefix(settings, polarization, output_channel_index,
                                             output_interval_index, is_imaginary);
  setGridderConfiguration(settings, observation_info, l_shift, m_shift, start_time);
  setSettingsKeywords(settings, command_line);
  setChannelKeywords(band_start_frequency, band_end_frequency, polarization, channel_info);
  setDeconvolutionKeywords(settings);
  if (deconvolution.has_value() && deconvolution->IsInitialized()) {
    setDeconvolutionResultKeywords(deconvolution->IterationNumber(), major_iteration);
  }
  if (is_model) _writer.SetUnit(aocommon::FitsWriter::JanskyPerPixel);
  if (settings.correct_pa && (polarization == aocommon::Polarization::StokesQ ||
                              polarization == aocommon::Polarization::StokesU)) {
    // WSClean::RunClean() rotates the images with these keywords once all images are written.
    math::SetFixedPolarizationFrame(_writer, observation_info.polRefRA, observation_info.polRefDec);
  }
}

WSCFitsWriter::WSCFitsWriter(aocommon::FitsReader& templateReader) : _writer(templateReader) {
  copyWSCleanKeywords(templateReader);
}

WSCFitsWriter::WSCFitsWriter(const aocommon::FitsWriter& writer) : _writer(writer) {}

void WSCFitsWriter::setSettingsKeywords(const Settings& settings, const std::string& commandLine) {
  _writer.SetOrigin("WSClean", "W-stacking imager written by Andre Offringa");
  _writer.AddHistory(commandLine);
  _writer.SetExtraKeyword("WSCVERSI", WSCLEAN_VERSION_STR);
  _writer.SetExtraKeyword("WSCVDATE", WSCLEAN_VERSION_DATE);
  if (settings.end_channel != 0) {
    _writer.SetExtraKeyword("WSCCHANS", settings.start_channel);
    _writer.SetExtraKeyword("WSCCHANE", settings.end_channel);
  }
  if (settings.end_timestep != 0) {
    _writer.SetExtraKeyword("WSCTIMES", settings.start_timestep);
    _writer.SetExtraKeyword("WSCTIMEE", settings.end_timestep);
  }
  _writer.SetExtraKeyword("WSCFIELD", settings.field_ids[0]);
}

void WSCFitsWriter::setGridderConfiguration(const Settings& settings,
                                            const ObservationInfo& observationInfo, double l_shift,
                                            double m_shift, double startTime) {
  _writer.SetImageDimensions(settings.trimmed_image_width, settings.trimmed_image_height,
                             observationInfo.phaseCentreRA, observationInfo.phaseCentreDec,
                             settings.pixel_scale_x, settings.pixel_scale_y);
  _writer.SetDate(startTime);
  _writer.SetPhaseCentreShift(l_shift, m_shift);
  _writer.SetTelescopeName(observationInfo.telescopeName);
  _writer.SetObserver(observationInfo.observer);
  _writer.SetObjectName(observationInfo.fieldName);
  _writer.SetExtraKeyword("WSCDATAC", settings.data_column_name);
  _writer.SetExtraKeyword("WSCWEIGH", settings.weight_mode.ToString());
  _writer.SetExtraKeyword("WSCGKRNL", settings.antialiasing_kernel_size);
}

void WSCFitsWriter::setDeconvolutionKeywords(const Settings& settings) {
  _writer.SetExtraKeyword("WSCNITER", settings.deconvolution_iteration_count);
  if (settings.absolute_deconvolution_threshold)
    _writer.SetExtraKeyword("WSCTHRES", *settings.absolute_deconvolution_threshold);
  _writer.SetExtraKeyword("WSCGAIN", settings.deconvolution_gain);
  _writer.SetExtraKeyword("WSCMGAIN", settings.deconvolution_m_gain);
  _writer.SetExtraKeyword("WSCNEGCM", settings.allow_negative_components);
  _writer.SetExtraKeyword("WSCNEGST", settings.stop_on_negative_components);
}

void WSCFitsWriter::setDeconvolutionResultKeywords(size_t minorIterationNr,
                                                   size_t majorIterationNr) {
  _writer.SetExtraKeyword("WSCMINOR", minorIterationNr);
  _writer.SetExtraKeyword("WSCMAJOR", majorIterationNr);
}

void WSCFitsWriter::setChannelKeywords(double band_start, double band_end,
                                       aocommon::Polarization polarization,
                                       const OutputChannelInfo& channel_info) {
  const double centre_frequency = 0.5 * (band_start + band_end);
  const double bandwidth = band_end - band_start;
  _writer.SetFrequency(centre_frequency, bandwidth);
  _writer.SetExtraKeyword("WSCIMGWG", channel_info.weight);
  /* This is the normalization factor that was applied. The factor is useful
   * to undo the normalization for e.g. conversion to Kelvins. */
  _writer.SetExtraKeyword("WSCNORMF", channel_info.normalizationFactor);
  _writer.SetExtraKeyword("WSCNWLAY", channel_info.wGridSize);
  _writer.SetExtraKeyword("WSCNVIS", channel_info.visibilityCount);
  _writer.SetExtraKeyword("WSCENVIS", channel_info.effectiveVisibilityCount);
  _writer.SetExtraKeyword("WSCVWSUM", channel_info.visibilityWeightSum);
  _writer.SetBeamInfo(channel_info.beamMaj, channel_info.beamMin, channel_info.beamPA);
  _writer.SetPolarization(polarization);
}

void WSCFitsWriter::copyWSCleanKeywords(aocommon::FitsReader& reader) {
  const size_t N_STRKEYWORDS = 4, N_DBLKEYWORDS = 20;
  const char* strKeywords[N_STRKEYWORDS] = {"WSCVERSI", "WSCVDATE", "WSCDATAC", "WSCWEIGH"};
  const char* dblKeywords[N_DBLKEYWORDS] = {
      "WSCIMGWG", "WSCNWLAY", "WSCGKRNL", "WSCCHANS", "WSCCHANE", "WSCTIMES", "WSCTIMEE",
      "WSCFIELD", "WSCNITER", "WSCNORMF", "WSCTHRES", "WSCGAIN",  "WSCMGAIN", "WSCNEGCM",
      "WSCNEGST", "WSCMINOR", "WSCMAJOR", "WSCNVIS",  "WSCENVIS", "WSCVWSUM"};
  for (size_t i = 0; i != N_STRKEYWORDS; ++i)
    _writer.CopyStringKeywordIfExists(reader, strKeywords[i]);
  for (size_t i = 0; i != N_DBLKEYWORDS; ++i)
    _writer.CopyDoubleKeywordIfExists(reader, dblKeywords[i]);
  math::CopyPolarizationFrame(reader, _writer);
}

void WSCFitsWriter::WriteImage(const std::string& suffix, const aocommon::Image& image) {
  std::string name = _filenamePrefix + '-' + suffix;
  WriteFullNameImage(name, image);
}

void WSCFitsWriter::WriteFullNameImage(const std::string& fullname, const aocommon::Image& image) {
  std::lock_guard fits_lock(io::FitsIOMutex());
  if (image.Width() != _writer.Width() || image.Height() != _writer.Height()) {
    aocommon::FitsWriter writer(_writer);
    writer.SetImageDimensions(image.Width(), image.Height(), _writer.RA(), _writer.Dec(),
                              _writer.PixelSizeX(), _writer.PixelSizeY());
    if (_writer.LShift() || _writer.MShift()) {
      writer.SetPhaseCentreShift(_writer.LShift(), _writer.MShift());
    }
    writer.Write(fullname, image.Data());
  } else {
    _writer.Write(fullname, image.Data());
  }
}

void WSCFitsWriter::WriteFullNameImage(const std::string& fullname, const aocommon::Image& image,
                                       const schaapcommon::facets::Facet& facet) {
  std::lock_guard fits_lock(io::FitsIOMutex());
  aocommon::FitsWriter writer(_writer);
  writer.SetImageDimensions(image.Width(), image.Height(), _writer.RA(), _writer.Dec(),
                            _writer.PixelSizeX(), _writer.PixelSizeY());
  int centreShiftX = facet.GetTrimmedBoundingBox().Centre().x - _writer.Width() / 2;
  int centreShiftY = facet.GetTrimmedBoundingBox().Centre().y - _writer.Height() / 2;
  double l_shift = _writer.LShift() - centreShiftX * _writer.PixelSizeX();
  double m_shift = _writer.MShift() + centreShiftY * _writer.PixelSizeY();
  writer.SetPhaseCentreShift(l_shift, m_shift);
  writer.Write(fullname, image.Data());
}

void WSCFitsWriter::WriteFullNameImage(const std::string& fullname,
                                       const schaapcommon::facets::FacetImage& facetimage) {
  std::lock_guard fits_lock(io::FitsIOMutex());
  aocommon::FitsWriter writer(_writer);
  writer.SetImageDimensions(facetimage.Width(), facetimage.Height(), _writer.RA(), _writer.Dec(),
                            _writer.PixelSizeX(), _writer.PixelSizeY());

  if (!facetimage.GetFacet()) {
    throw std::runtime_error(
        "WSCFitsWriter::WriteFullNameImage can not write a FacetImage when its "
        "facet is not set.");
  }
  schaapcommon::facets::PixelPosition centre_pixel =
      facetimage.GetFacet()->GetUntrimmedBoundingBox().Centre();

  int centreShiftX = centre_pixel.x - _writer.Width() / 2;
  int centreShiftY = centre_pixel.y - _writer.Height() / 2;
  double l_shift = _writer.LShift() - centreShiftX * _writer.PixelSizeX();
  double m_shift = _writer.MShift() + centreShiftY * _writer.PixelSizeY();
  writer.SetPhaseCentreShift(l_shift, m_shift);
  writer.Write(fullname, facetimage.Data(0));
}

void WSCFitsWriter::WriteUV(const std::string& suffix, const aocommon::Image& image) {
  std::string name = _filenamePrefix + '-' + suffix;
  const aocommon::FitsWriter::Unit prior_unit = _writer.GetUnit();
  const size_t prior_width = _writer.Width();
  const size_t prior_height = _writer.Height();
  _writer.SetImageDimensions(image.Width(), image.Height());
  _writer.SetIsUV(true);
  _writer.SetUnit(aocommon::FitsWriter::Jansky);
  {
    std::lock_guard fits_lock(io::FitsIOMutex());
    _writer.Write(name, image.Data());
  }
  _writer.SetIsUV(false);
  _writer.SetImageDimensions(prior_width, prior_height);
  _writer.SetUnit(prior_unit);
}

void WSCFitsWriter::Restore(const Settings& settings) {
  aocommon::FitsReader imgReader(settings.restore_input), modReader(settings.restore_model);
  if (imgReader.ImageWidth() != modReader.ImageWidth() ||
      imgReader.ImageHeight() != modReader.ImageHeight())
    throw std::runtime_error("Image and model images have different dimensions!");
  aocommon::UVector<float> image(imgReader.ImageWidth() * imgReader.ImageHeight()),
      model(modReader.ImageWidth() * modReader.ImageHeight());
  imgReader.Read(image.data());
  modReader.Read(model.data());

  double beamMaj, beamMin, beamPA;
  if (settings.manual_beam_major_size != 0.0) {
    beamMaj = settings.manual_beam_major_size;
    beamMin = settings.manual_beam_minor_size;
    beamPA = settings.manual_beam_pa;
  } else {
    beamMaj = imgReader.BeamMajorAxisRad();
    beamMin = imgReader.BeamMinorAxisRad();
    beamPA = imgReader.BeamPositionAngle();
  }

  long double pixel_size_x = imgReader.PixelSizeX();
  long double pixel_size_y = imgReader.PixelSizeY();
  if (pixel_size_x == 0.0 || pixel_size_y == 0.0) {
    pixel_size_x = settings.pixel_scale_x;
    pixel_size_y = settings.pixel_scale_y;
    if (pixel_size_x == 0.0 || pixel_size_y == 0.0) {
      throw std::runtime_error(
          "Input fits file specifies no pixel size and no -scale was given: "
          "can't restore with no pixel size");
    }
  }
  schaapcommon::math::RestoreImage(image.data(), model.data(), imgReader.ImageWidth(),
                                   imgReader.ImageHeight(), beamMaj, beamMin, beamPA, pixel_size_x,
                                   pixel_size_y);

  aocommon::FitsWriter writer(WSCFitsWriter(imgReader).Writer());
  writer.SetBeamInfo(beamMaj, beamMin, beamPA);
  writer.Write(settings.restore_output, image.data());
}

void WSCFitsWriter::RestoreList(const Settings& settings) {
  const Model model = BBSModel::Read(settings.restore_model);
  aocommon::FitsReader imgReader(settings.restore_input);
  aocommon::Image image(imgReader.ImageWidth(), imgReader.ImageHeight());
  imgReader.Read(image.Data());

  double beamMaj, beamMin, beamPA;
  if (settings.manual_beam_major_size != 0.0) {
    beamMaj = settings.manual_beam_major_size;
    beamMin = settings.manual_beam_minor_size;
    beamPA = settings.manual_beam_pa;
  } else {
    beamMaj = imgReader.BeamMajorAxisRad();
    beamMin = imgReader.BeamMinorAxisRad();
    beamPA = imgReader.BeamPositionAngle();
  }

  double frequency = imgReader.Frequency();
  double bandwidth = imgReader.Bandwidth();

  renderer::ImageCoordinateSettings imageSettings(imgReader);
  renderer::RestoreWithEllipticalBeam(image, imageSettings, model, beamMaj, beamMin, beamPA,
                                      frequency - bandwidth * 0.5, frequency + bandwidth * 0.5,
                                      aocommon::Polarization::StokesI);

  aocommon::FitsWriter writer(WSCFitsWriter(imgReader).Writer());
  writer.SetBeamInfo(beamMaj, beamMin, beamPA);
  writer.Write(settings.restore_output, image.Data());
}

WSCFitsWriter CreateJobFitsWriter(const GriddingJob& job, const Settings& settings,
                                  const OutputChannelInfo& channel_info,
                                  aocommon::Polarization polarization, bool is_imaginary,
                                  bool is_model, double start_time) {
  return WSCFitsWriter(job.band_start_frequency, job.band_end_frequency, job.output_channel_index,
                       job.output_interval_index, polarization, is_imaginary, settings,
                       std::nullopt, job.observationInfo, job.user_l_shift, job.user_m_shift,
                       job.major_iteration, settings.CommandLine(), channel_info, is_model,
                       start_time);
}

}  // namespace wsclean
