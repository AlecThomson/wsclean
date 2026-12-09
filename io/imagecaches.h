#ifndef WSCLEAN_IO_IMAGE_CACHES_H_
#define WSCLEAN_IO_IMAGE_CACHES_H_

#include <functional>
#include <map>
#include <mutex>
#include <utility>

#include "cachedimageset.h"
#include "wscfitswriter.h"
#include "../main/settings.h"

namespace wsclean {

/**
 * Owns the image caches of one node, one per (kind, interval). A cache holds
 * the images of all channels. Each cache is initialized exactly once, by the
 * first caller; later callers (the gridding code of other channels, facets and
 * major iterations, and WSClean) get the same object. Thread safe. Caches, and
 * the files they stored, live until the registry is destroyed.
 *
 * In single image mode (one polarization, one channel, no facets) a cache
 * keeps its image in memory, so all parties must use the same object; that is
 * why WSClean retrieves its caches from here instead of owning them.
 *
 * The interval is part of the key because the registry of an MPI worker lasts
 * for the whole run, whereas the main node makes a new registry per interval.
 */
class ImageCacheRegistry {
 public:
  enum class Kind { kPsf, kResidual };

  /**
   * Returns the cache of the given kind and interval. A new cache is
   * initialized with InitializeImageCache().
   * @param has_facets Whether the images of the cache are stored per facet,
   * see InitializeImageCache(). All callers must pass the same value.
   * @param create_writer Creates the writer for the temporary files of a new
   * cache; it is only called when the cache is created.
   */
  CachedImageSet* GetOrCreate(Kind kind, size_t interval_index, const Settings& settings,
                              bool has_facets, const std::function<WSCFitsWriter()>& create_writer);

 private:
  struct Entry {
    std::once_flag once;
    CachedImageSet cache;
  };
  std::mutex mutex_;
  std::map<std::pair<Kind, size_t>, Entry> entries_;
};

/**
 * The PSF and residual caches are written by the gridding code and read by
 * WSClean, possibly on different nodes that share a file system. All parties
 * must therefore initialize them identically: everything, including the file
 * names, follows from the settings, the kind of cache and whether its images
 * are stored per facet.
 * @param has_facets True when the images are stored per facet: with facets, or
 * for PSFs also with direction dependent PSFs. Only the fact that there are
 * facets matters, not their number.
 */
inline void InitializeImageCache(const WSCFitsWriter& writer, const Settings& settings,
                                 ImageCacheRegistry::Kind kind, bool has_facets,
                                 CachedImageSet& cache) {
  const size_t facet_count = has_facets ? 1 : 0;
  if (kind == ImageCacheRegistry::Kind::kPsf) {
    cache.Initialize(writer, 1, settings.channels_out, facet_count, settings.prefix_name + "-psf");
  } else {
    cache.Initialize(writer, settings.polarizations.size(), settings.channels_out, facet_count,
                     settings.prefix_name + "-residual");
  }
}

inline CachedImageSet* ImageCacheRegistry::GetOrCreate(
    Kind kind, size_t interval_index, const Settings& settings, bool has_facets,
    const std::function<WSCFitsWriter()>& create_writer) {
  Entry* entry;
  {
    std::lock_guard<std::mutex> lock(mutex_);
    entry = &entries_[std::make_pair(kind, interval_index)];
  }
  std::call_once(entry->once, [&]() {
    InitializeImageCache(create_writer(), settings, kind, has_facets, entry->cache);
  });
  return &entry->cache;
}

}  // namespace wsclean

#endif
