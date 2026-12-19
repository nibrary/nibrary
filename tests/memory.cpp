// Measures how much memory is in use. See checkNoLeak in helpers.h

#include <atomic>
#include <cstddef>
#include <cstdlib>
#include <new>

#if defined(__SANITIZE_ADDRESS__)
    #define HAS_ASAN
#elif defined(__has_feature)
    #if __has_feature(address_sanitizer)
        #define HAS_ASAN
    #endif
#endif

#if defined(HAS_ASAN) && !defined(_MSC_VER)

// AddressSanitizer knows about all the allocations, including those made with malloc
extern "C" std::size_t __sanitizer_get_current_allocated_bytes(); // Not all compilers have the header for this

long long memoryInUse() { return static_cast<long long>(__sanitizer_get_current_allocated_bytes()); }

#elif defined(HAS_ASAN)

long long memoryInUse() { return 0; }

#else

// Otherwise, count the blocks that are allocated with new and not yet deleted.
// The array and nothrow versions use these too.
static std::atomic<long long> blockCount{0};

long long memoryInUse() { return blockCount.load(); }

void* operator new(std::size_t size)
{
    void* p = std::malloc(size == 0 ? 1 : size);
    if (p == nullptr) throw std::bad_alloc();
    blockCount.fetch_add(1, std::memory_order_relaxed);
    return p;
}

void operator delete(void* p) noexcept
{
    if (p == nullptr) return;
    blockCount.fetch_sub(1, std::memory_order_relaxed);
    std::free(p);
}

void operator delete(void* p, std::size_t) noexcept { operator delete(p); }

#endif
