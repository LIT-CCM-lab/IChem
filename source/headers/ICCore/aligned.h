#ifndef ICCORE_ALIGNED_H
#define ICCORE_ALIGNED_H

#include <cstddef>
#include <new>
#include <vector>

namespace ICCore
{

/**
 * @brief Allocator of over-aligned storage (default: 64 bytes, one cache
 * line / one AVX-512 register), for the structure-of-arrays coordinates
 */
template <class T, std::size_t Alignment = 64>
class AlignedAllocator
{
public:
    using value_type = T;

    template <class U>
    struct rebind { using other = AlignedAllocator<U, Alignment>; };

    AlignedAllocator() noexcept = default;
    template <class U>
    AlignedAllocator(const AlignedAllocator<U, Alignment>&) noexcept {}

    T* allocate(std::size_t n)
    {
        return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t{Alignment}));
    }

    void deallocate(T* p, std::size_t) noexcept
    {
        ::operator delete(p, std::align_val_t{Alignment});
    }

    friend bool operator==(const AlignedAllocator&, const AlignedAllocator&) { return true; }
};

template <class T>
using AlignedVector = std::vector<T, AlignedAllocator<T>>;

}

#endif // ICCORE_ALIGNED_H
