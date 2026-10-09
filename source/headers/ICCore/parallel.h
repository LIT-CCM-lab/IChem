#ifndef ICCORE_PARALLEL_H
#define ICCORE_PARALLEL_H

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

/**
 * @file parallel.h
 * @brief Loops whose iterations run on several threads.
 */
namespace ICCore
{

/** @brief Number of threads for a thread option: 0 means one per hardware thread */
inline unsigned threadCount(unsigned option)
{
    return option == 0 ? std::max(1u, std::thread::hardware_concurrency()) : option;
}

/**
 * @brief body(k) for k in [0, n), on up to `threads` threads (in this thread
 * when 1). The iterations must be independent; the first exception thrown
 * stops the loop and is rethrown.
 */
template <class Body>
void parallelFor(std::size_t n, unsigned threads, Body&& body)
{
    if (threads <= 1 || n <= 1)
    {
        for (std::size_t k = 0; k < n; ++k) body(k);
        return;
    }

    std::atomic<std::size_t> next{0};
    std::exception_ptr error;
    std::mutex errorMutex;
    auto worker = [&]() {
        try
        {
            for (std::size_t k = next.fetch_add(1); k < n; k = next.fetch_add(1)) body(k);
        }
        catch (...)
        {
            std::lock_guard<std::mutex> lock(errorMutex);
            if (!error) error = std::current_exception();
            next = n;
        }
    };

    std::vector<std::thread> pool;
    const std::size_t numThreads = std::min<std::size_t>(threads, n);
    for (std::size_t t = 0; t < numThreads; ++t) pool.emplace_back(worker);
    for (std::thread& thread : pool) thread.join();
    if (error) std::rethrow_exception(error);
}

}

#endif // ICCORE_PARALLEL_H
