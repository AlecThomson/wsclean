#ifndef WSCLEAN_WGRIDDER_VISIBILITY_CALLBACK_H_
#define WSCLEAN_WGRIDDER_VISIBILITY_CALLBACK_H_

#include <complex>
#include <cstddef>

#include "wgridderbase.h"

namespace wsclean {

// A plain function pointer: a std::function costs an extra call per visibility.
using VisibilityCallbackFunction = const std::complex<float>(size_t,
                                                             const VisibilityCallbackData &);

/**
 * Returns the function that corrects and collapses the visibility with the
 * given index, for the corrections that the gridder in @p data applies.
 *
 * It does not depend on the library that does the gridding. For DUCC, this
 * avoids an instantiation of DUCC for every combination of corrections, which
 * would lead to long compile times and large binaries. Calling a function for
 * every visibility was measured to be about 5% faster than such instantiations.
 *
 * @param n_polarizations The number of polarizations per visibility.
 */
VisibilityCallbackFunction *SelectVisibilityCallback(GainMode mode, size_t n_polarizations,
                                                     const VisibilityCallbackData &data);

}  // namespace wsclean

#endif  // WSCLEAN_WGRIDDER_VISIBILITY_CALLBACK_H_
