#ifndef WSCLEAN_GRIDDING_ATERM_MAKER_H_
#define WSCLEAN_GRIDDING_ATERM_MAKER_H_

#ifdef HAVE_EVERYBEAM

#include <memory>

#include <EveryBeam/aterms/atermbase.h>

#include <aocommon/coordinatesystem.h>

namespace wsclean {

class MSProvider;
class Settings;

/**
 * Creates the object that evaluates the a-terms that the settings request, or
 * returns nullptr if they do not request any.
 * @param system The directions in which the a-terms are evaluated.
 */
std::unique_ptr<everybeam::aterms::ATermBase> MakeATermMaker(
    const Settings& settings, MSProvider& ms_provider, const aocommon::CoordinateSystem& system);

}  // namespace wsclean

#endif  // HAVE_EVERYBEAM

#endif
