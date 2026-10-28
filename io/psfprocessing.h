#ifndef WSCLEAN_IO_PSF_PROCESSING_H_
#define WSCLEAN_IO_PSF_PROCESSING_H_

#include <cstddef>
#include <functional>
#include <string>

#include <aocommon/image.h>

#include <schaapcommon/facets/facet.h>

#include "wscfitswriter.h"
#include "../main/settings.h"
#include "../structures/outputchannelinfo.h"

namespace wsclean {

/**
 * Saves the real and imaginary part of the uv plane of an image.
 */
void SaveUvImage(const aocommon::Image& image, double normalization_factor,
                 const std::string& prefix, WSCFitsWriter& writer);

// Describes which PSF is being processed by ProcessFullPsf().
struct FullPsfInfo {
  size_t facet_index = 0;
  // Only dereferenced for direction dependent PSFs.
  const schaapcommon::facets::Facet* facet = nullptr;
  bool is_dd_psf = false;
  double spectral_index_correction = 1.0;
  size_t channel_index = 0;
  size_t interval_index = 0;
};

/**
 * Normalizes a full size PSF, fits its beam, and writes the PSF to a fits file.
 * This is used by the gridding code (when a PSF is not split in facets) and by
 * WSClean (for PSFs that are stitched from facets).
 *
 * @param create_writer Creates the fits writer for the given channel info,
 * which holds the fitting result.
 * @return True when the fitting result was stored in channel_info, i.e., when
 * this is the main PSF or the direction dependent PSF at the image centre.
 */
bool ProcessFullPsf(const Settings& settings, const FullPsfInfo& psf,
                    const std::function<WSCFitsWriter(const OutputChannelInfo&)>& create_writer,
                    aocommon::Image& image, OutputChannelInfo& channel_info);

/**
 * Processes the full size PSF of an imaging table entry, see the overload
 * above. Used for PSFs that are stitched from facets or read from disk.
 * @param channel_info The info of the entry's output channel.
 */
bool ProcessFullPsf(const Settings& settings, const ImagingTableEntry& entry,
                    const WSCFitsWriterFactory& writer_factory, aocommon::Image& image,
                    OutputChannelInfo& channel_info);

}  // namespace wsclean

#endif
