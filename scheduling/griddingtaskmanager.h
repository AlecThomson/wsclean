#ifndef GRIDDING_TASK_MANAGER_H_
#define GRIDDING_TASK_MANAGER_H_

#include <deque>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

#include "griddingtask.h"
#include "griddingresult.h"

#include "../gridding/h5solutiondata.h"
#include "../io/imagecaches.h"
#include "../main/settings.h"
#include "../structures/resources.h"

namespace wsclean {

class MSGridderManagerScheduler;

class GriddingTaskManager {
 public:
  class WriterLock {
   public:
    virtual ~WriterLock() = default;
  };

 public:
  explicit GriddingTaskManager(const Settings& settings);

  virtual ~GriddingTaskManager();

  const Settings& GetSettings() const { return settings_; }

  void SetWriterLockManager(GriddingTaskManager& manager) { writer_lock_manager_ = &manager; }

  /**
   * Returns the image cache (PSF or residual) of the given interval, creating
   * it if it does not exist yet; see ImageCacheRegistry::GetOrCreate(). The
   * cache is shared with the gridding code that runs through this manager and
   * lives as long as this manager does.
   */
  CachedImageSet* GetImageCache(ImageCacheRegistry::Kind kind, size_t interval_index,
                                bool has_facets,
                                const std::function<WSCFitsWriter()>& create_writer) {
    return image_cache_registry_->GetOrCreate(kind, interval_index, settings_, has_facets,
                                              create_writer);
  }

  /**
   * Makes this manager use the image caches of owner instead of its own.
   * Used by the MPIScheduler, which runs the tasks of the main node through a
   * local scheduler: the gridding code of that scheduler and WSClean must
   * share the caches. The owner must outlive this manager.
   */
  void ShareImageCacheRegistry(GriddingTaskManager& owner) {
    image_cache_registry_ = owner.image_cache_registry_;
  }

  /**
   * Initialize writer groups. Call this function before scheduling Predict
   * tasks in order to initialize the writer locks.
   *
   * @param nWriterGroups The number of writer groups.
   */
  virtual void Start(size_t num_parallel_tasks, [[maybe_unused]] size_t num_writer_groups) = 0;

  /**
   * Obtains a lock for the given @p writer_group_index.
   * The default implementation returns a dummy lock: Since it runs all tasks
   * sequentially, locking is not needed.
   * @return A lock object. Destroying the object releases the lock.
   */
  virtual std::unique_ptr<WriterLock> GetLock([[maybe_unused]] size_t writer_group_index) {
    return nullptr;
  }

  /**
   * Add the given task to the queue of tasks to be run. After finishing
   * the task, the callback is called with the results. The callback will
   * always run in the thread of the caller.
   * Depending on the type of gridding task manager, this call might block.
   *
   * This implementation runs the task directly and blocks until done.
   */
  virtual void Run(GriddingTask&& task, std::function<void(GriddingResult&)> finishCallback) = 0;

  /**
   * Block until all tasks have finished.
   */
  virtual void Finish() = 0;

  /**
   * Make the gridding task manager according to the settings.
   */
  static std::unique_ptr<GriddingTaskManager> Make(const Settings& settings);

 protected:
  Resources GetResources() const;

  /**
   * Run the provided task with the specified resources.
   * @param task A possibly compound gridding task.
   *        RunDirect() moves large values for the given facets out of the task.
   * @param facet_indices A list with the indices of the facets which should be
   *        gridded. The sequential GriddingTaskManager supplies all facets.
   *        The parallel ThreadedScheduler supplies a single facet and does
   *        multiple RunDirect calls for different facets in parallel.
   * @param resources Resources for creating the gridder.
   * @param result [out] Storage for gridding result.
   *        result.facets should have an entry for each facet.
   *        RunDirect() only updates the result for the given facet indices.
   *        When the first facet index is 0, it also updates the generic
   *        result part, which is equal for all facets.
   * @param result_mutex Protects concurrent accesses to result fields that
   *        are updated for each facet.
   */
  void RunDirect(
      GriddingTask& task, const std::vector<size_t>& facet_indices, const Resources& resources,
      GriddingResult& result, std::mutex& result_mutex,
      std::function<void(std::unique_ptr<MSGridderManagerScheduler>&)> signal_last_work_has_started,
      std::unique_ptr<MSGridderManagerScheduler> scheduler = nullptr);

 private:
  const Settings& settings_;

  H5SolutionData solution_data_;

  /**
   * Writer lock manager for the scheduler.
   * By default, it equals the 'this' pointer.
   * When the GriddingTaskManager is used within an MPIScheduler,
   * it may point to the MPIScheduler.
   */
  GriddingTaskManager* writer_lock_manager_;

  /**
   * Image caches of this node, created on demand per (kind, interval)
   * by WSClean and by the MSGridderManagers that RunDirect creates.
   * image_cache_registry_ points to own_image_cache_registry_, unless
   * ShareImageCacheRegistry() was called.
   */
  ImageCacheRegistry own_image_cache_registry_;
  ImageCacheRegistry* image_cache_registry_ = &own_image_cache_registry_;

  /**
   * Instead of deleting schedulers after use keep a reusable cache. That way we
   * can re-use them across the entire program run (if doing e.g. multiple major
   * cycles) Rather then repeatedly creating/destroying threading resources.
   */
  std::mutex scheduler_creation_mutex_;
  std::map<size_t, std::deque<std::unique_ptr<MSGridderManagerScheduler>>> scheduler_cache_;
};

}  // namespace wsclean

#endif
