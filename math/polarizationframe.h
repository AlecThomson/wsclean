#ifndef WSCLEAN_MATH_POLARIZATION_FRAME_H_
#define WSCLEAN_MATH_POLARIZATION_FRAME_H_

#include <cstddef>
#include <optional>
#include <string>

#include <aocommon/fits/fitsreader.h>
#include <aocommon/fits/fitswriter.h>
#include <aocommon/image.h>
#include <aocommon/polarization.h>

namespace wsclean {

struct ObservationInfo;
struct Settings;

namespace math {

/**
 * Describes to what the linear polarization of a Stokes Q or U image is referenced.
 *
 * Gridding and deconvolution are done with Q and U referenced to north at a single direction, for
 * the entire image. Meridians converge towards the poles, so away from that direction this is not
 * the local north that the IAU convention requires.
 *
 * The frame is stored in the FITS keywords POLFRAME (NORTH or FIXED), POLRA and POLDEC (degrees).
 * The reference direction is also stored for NORTH, so that the rotation can be undone.
 */
struct PolarizationFrame {
  /// True if Q and U are referenced to north at each pixel, false if to north at the reference.
  bool is_north;
  /// Reference direction in radians. Only optional for NORTH images made by other software.
  std::optional<double> ra;
  std::optional<double> dec;
};

/**
 * Position angle in radians, from local north through east, at (ra, dec) of the direction that is
 * north at the reference direction. All parameters are in radians.
 */
double PolarizationFrameAngle(double ra, double dec, double reference_ra, double reference_dec);

/// Reads the frame keywords. Returns an empty optional if the file has none.
std::optional<PolarizationFrame> ReadPolarizationFrame(aocommon::FitsReader& reader);

/// Sets the keywords of an image that is not (yet) corrected.
void SetFixedPolarizationFrame(aocommon::FitsWriter& writer, double reference_ra,
                               double reference_dec);

/// Replaces any frame keywords of the writer by those of the reader, if it has them.
void CopyPolarizationFrame(aocommon::FitsReader& reader, aocommon::FitsWriter& writer);

/**
 * Rotates the Stokes Q and U images of one interval on disk to north at each pixel. This includes
 * the MFS images and the beam-corrected images. Only images with a FIXED frame are changed, so
 * files that weren't written by this run and files that are already rotated are left alone.
 */
void CorrectPolarizationAngles(const Settings& settings, size_t interval_index);

/**
 * Reads an image for use in gridding or deconvolution. If it is a Stokes Q or U image that was
 * rotated to north at each pixel, that rotation is undone.
 * @param reader Reader for the requested polarization.
 * @param counterpart_filename The file with the other one of Q and U. Only used when the image was
 * rotated.
 */
void ReadImageInFixedFrame(const Settings& settings, aocommon::FitsReader& reader,
                           aocommon::Polarization polarization,
                           const std::string& counterpart_filename, aocommon::Image& image);

}  // namespace math
}  // namespace wsclean

#endif
