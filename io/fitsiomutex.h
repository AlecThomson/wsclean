#ifndef WSCLEAN_IO_FITSIOMUTEX_H_
#define WSCLEAN_IO_FITSIOMUTEX_H_

#include <mutex>

#include <fitsio.h>

namespace wsclean::io {

/**
 * A mutex that is only locked when cfitsio is not reentrant. A cfitsio that is
 * built with --enable-reentrant can read and write different files from
 * several threads at once.
 */
class FitsMutex {
 public:
  void lock() {
    if (!is_reentrant_) mutex_.lock();
  }
  void unlock() {
    if (!is_reentrant_) mutex_.unlock();
  }

 private:
  const bool is_reentrant_ = fits_is_reentrant();
  std::mutex mutex_;
};

/**
 * Process-wide guard for FITS I/O.
 *
 * CachedImageSet and WSCFitsWriter perform FITS reads/writes from worker
 * threads. WSClean already initializes cfitsio once during startup to avoid an
 * initialization race; this mutex keeps the actual FitsReader/FitsWriter calls
 * serialized as well, unless cfitsio is reentrant.
 */
inline FitsMutex& FitsIOMutex() {
  static FitsMutex mutex;
  return mutex;
}

}  // namespace wsclean::io

#endif  // WSCLEAN_IO_FITSIOMUTEX_H_
