// Native dyadic Collatz derivative energy, by exact valuation, on Apple Metal.
// Build from this directory:
// xcrun clang++ -O3 -fobjc-arc -std=c++17 -framework Metal -framework Foundation metal_strata.mm -o metal_strata
// Invoke as ./metal_strata h lowBits [firstHighDirection [highDirectionCount]]
//
// For the full h=23 census use "metal_strata 23 11". For an independently
// replayable piece use, for example, "metal_strata 23 11 123 2". A partial
// row contains only contributions from 0 < d < 2^(h-1). To reconstruct a
// full row from disjoint high-direction intervals, sum each stratum, add
// 2^(2h) in stratum h-1, and add a further 2^(2h) to get the raw total.
//
// For each d with least set bit b, take x<2^(h-1) with bit b clear. The
// partners x XOR d and the two top-bit translates give four inputs
// with identical derivative y. The top-bit translate of d supplies a second
// equal energy. Thus a bucket with c canonical representatives contributes
// 2*(4*c)^2 = 32*c^2. Low and high parts below are coordinated by preserving
// the exact derivative low value for each workgroup. No random sampling.
// A workgroup bucket has <=2^(h-2) entries. The full native sum for h<=24
// fits uint64_t by the width-21 exact row and the eight-lifts bound.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using U = uint32_t;
using Wide = uint64_t;
struct Group {
    U dl, offset, length;
};
struct Params {
    U H, dh, start, lowSize;
};
static const char *source = R"MSL(
#include <metal_stdlib>
using namespace metal;
struct Group {
    uint dl, offset, length;
};
struct Params {
    uint H, dh, start, lowSize;
};
kernel void energy(const device ushort *q [[buffer(0)]], const device ushort *loList [[buffer(1)]],
                   const device Group *groups [[buffer(2)]], device ulong *scores [[buffer(3)]],
                   constant Params &p [[buffer(4)]],
                   threadgroup atomic_uint *bins [[threadgroup(0)]],
                   uint g [[threadgroup_position_in_grid]], uint t [[thread_index_in_threadgroup]],
                   uint nt [[threads_per_threadgroup]]) {
    const Group r = groups[p.start + g];
    for (uint j = t; j < 2 * p.H; j += nt)
        atomic_store_explicit(bins + j, 0, memory_order_relaxed);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    // Different low outputs live in different groups. Within this
    // group the high derivative is the complete remaining bucket key.
    if (r.dl) {
        for (uint row = 0; row < r.length; ++row) {
            uint l = loList[r.offset + row];
            const device ushort *a = q + l * p.H, *b = q + (l ^ r.dl) * p.H;
            for (uint i = t; i < p.H; i += nt) {
                uint y = a[i] ^ b[i ^ p.dh];
                atomic_fetch_add_explicit(bins + y, 1, memory_order_relaxed);
            }
        }
    } else {
        // dh>0. A representative has its least changed high bit clear.
        uint bit = p.dh & -p.dh;
        for (uint l = 0; l < p.lowSize; ++l) {
            const device ushort *a = q + l * p.H;
            for (uint j = t; j < p.H / 2; j += nt) {
                uint i = (j & (bit - 1)) + 2 * (j & ~(bit - 1));
                uint y = a[i] ^ a[i ^ p.dh];
                atomic_fetch_add_explicit(bins + y, 1, memory_order_relaxed);
            }
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    ulong sum = 0;
    for (uint j = t; j < 2 * p.H; j += nt) {
        ulong c = atomic_load_explicit(bins + j, memory_order_relaxed);
        sum += c * c;
    }
    // Use the existing threadgroup arena after every histogram read is done.
    threadgroup_barrier(mem_flags::mem_threadgroup);
    threadgroup ulong *partial = (threadgroup ulong *)bins;
    partial[t] = sum;
    for (uint stride = nt / 2; stride; stride /= 2) {
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (t < stride)
            partial[t] += partial[t + stride];
    }
    if (t == 0)
        scores[g] = partial[0];
}
)MSL";

std::vector<U> parity(U h) {
    std::vector<U> q{0};
    for (U j = 0; j < h; ++j) {
        U m = q.size();
        std::vector<U> out(2 * m);
        for (U i = 0; i < m; ++i) {
            out[2 * i] = 2 * q[i];
            out[2 * i + 1] = 1 + 2 * q[(3 * i + 2) & (m - 1)];
        }
        q.swap(out);
    }
    return q;
}
template <class T> id<MTLBuffer> buffer(id<MTLDevice> device, const std::vector<T> &x) {
    id<MTLBuffer> b = [device newBufferWithBytes:x.data()
                                          length:x.size() * sizeof(T)
                                         options:MTLResourceStorageModeShared];
    if (!b)
        throw std::runtime_error("Metal buffer allocation failed");
    return b;
}
int run(int argc, char **argv) {
    if (argc < 3 || argc > 5)
        throw std::runtime_error(
            "usage: metal_strata h lowBits [firstHighDirection [highDirectionCount]]");
    int h = std::stoi(argv[1]), k = std::stoi(argv[2]);
    if (h < 3 || h > 24 || k < 1 || k >= h - 1 || k > 14 || h - k > 13)
        throw std::runtime_error("require 3<=h<=24, 0<k<h-1, k<=14, h-k<=13");
    U n = 1u << h, L = 1u << k, H = n / (2 * L);
    U first = argc >= 4 ? std::stoul(argv[3]) : 0,
      count = argc >= 5 ? std::stoul(argv[4]) : H - first;
    if (first >= H || !count || count > H - first)
        throw std::runtime_error("bad high direction interval");
    id<MTLDevice> device = MTLCreateSystemDefaultDevice();
    if (!device)
        throw std::runtime_error("Metal device unavailable");
    NSError *error = nil;
    id<MTLLibrary> lib = [device newLibraryWithSource:[NSString stringWithUTF8String:source]
                                              options:nil
                                                error:&error];
    if (!lib)
        throw std::runtime_error(error.localizedDescription.UTF8String);
    id<MTLComputePipelineState> pipeline =
        [device newComputePipelineStateWithFunction:[lib newFunctionWithName:@"energy"]
                                              error:&error];
    if (!pipeline)
        throw std::runtime_error(error.localizedDescription.UTF8String);
    U nt = std::min<U>(128, H);
    const U arena = std::max(2 * H * U(sizeof(U)), nt * U(sizeof(Wide)));
    if (arena > device.maxThreadgroupMemoryLength || nt > pipeline.maxTotalThreadsPerThreadgroup)
        throw std::runtime_error("threadgroup allocation too large");
    auto q = parity(h);
    // Transpose Q so threads reading consecutive high inputs access
    // consecutive entries. h-k<=13 guarantees the high output fits uint16_t.
    std::vector<uint16_t> trans(n / 2);
    for (U l = 0; l < L; ++l)
        for (U i = 0; i < H; ++i)
            trans[l * H + i] = q[i * L + l] >> k;
    std::vector<Group> groups{{0, 0, 0}};
    std::vector<uint16_t> low;
    // Compatibility of Q with reduction mod L makes the low derivative depend
    // only on l and dl. One group per (dl, actual low derivative), so GPU
    // buckets at different groups are disjoint even for the same d.
    for (int v = 0; v < k; ++v) {
        U bit = 1u << v;
        for (U dl = bit; dl < L; dl += 2 * bit) {
            std::vector<std::vector<uint16_t>> byLow(L / (2 * bit));
            for (U l = 0; l < L; ++l)
                if (!(l & bit)) {
                    U y = (q[l] ^ q[l ^ dl]) & (L - 1);
                    byLow[y >> (v + 1)].push_back(l);
                }
            for (const auto &ls : byLow)
                if (!ls.empty()) {
                    groups.push_back({dl, U(low.size()), U(ls.size())});
                    low.insert(low.end(), ls.begin(), ls.end());
                }
        }
    }
    auto qb = buffer(device, trans), lb = buffer(device, low), gb = buffer(device, groups);
    const U chunk = 8192;
    id<MTLBuffer> out = [device newBufferWithLength:chunk * sizeof(Wide)
                                            options:MTLResourceStorageModeShared];
    id<MTLCommandQueue> queue = [device newCommandQueue];
    if (!out || !queue)
        throw std::runtime_error("Metal allocation failed");
    std::vector<Wide> sums(h);
    const auto start = std::chrono::steady_clock::now();
    std::cerr << device.name.UTF8String << " h=" << h << " lowBits=" << k << " H=" << H
              << " groups=" << groups.size() << " interval=[" << first << "," << first + count
              << ")" << std::endl;
    for (U dh = first; dh < first + count; ++dh) {
        for (U pos = dh ? 0 : 1; pos < groups.size(); pos += chunk)
            @autoreleasepool {
                U len = std::min<U>(chunk, groups.size() - pos);
                id<MTLCommandBuffer> cmd = [queue commandBuffer];
                id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
                [enc setComputePipelineState:pipeline];
                [enc setBuffer:qb offset:0 atIndex:0];
                [enc setBuffer:lb offset:0 atIndex:1];
                [enc setBuffer:gb offset:0 atIndex:2];
                [enc setBuffer:out offset:0 atIndex:3];
                Params p{H, dh, pos, L};
                [enc setBytes:&p length:sizeof(p) atIndex:4];
                [enc setThreadgroupMemoryLength:arena atIndex:0];
                [enc dispatchThreadgroups:MTLSizeMake(len, 1, 1)
                    threadsPerThreadgroup:MTLSizeMake(nt, 1, 1)];
                [enc endEncoding];
                [cmd commit];
                [cmd waitUntilCompleted];
                if (cmd.status != MTLCommandBufferStatusCompleted)
                    throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
                const Wide *score = static_cast<const Wide *>(out.contents);
                for (U j = 0; j < len; ++j) {
                    U dl = groups[pos + j].dl;
                    U v = dl ? __builtin_ctz(dl) : k + __builtin_ctz(dh);
                    sums[v] += 32 * score[j];
                }
            }
        if (((dh - first + 1) % 32) == 0 || dh + 1 == first + count)
            std::cerr
                << "high=" << dh + 1 << " elapsed_seconds="
                << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                << std::endl;
    }
    // d=0 and d=2^(h-1) each supply a whole square n*n. The former is
    // included only in raw and the latter belongs to valuation h-1.
    const bool full = (first == 0 && count == H);
    if (full)
        sums.back() = Wide(n) * n;
    Wide raw = std::accumulate(sums.begin(), sums.end(), full ? Wide(n) * n : Wide(0));
    std::cout << (full ? "ordinary" : "partial") << " h=" << h << " raw=" << raw << " strata=";
    for (auto s : sums)
        std::cout << " " << s;
    std::cout << std::endl;
    return 0;
}
int main(int argc, char **argv) {
    @autoreleasepool {
        try {
            return run(argc, argv);
        } catch (const std::exception &e) {
            std::cerr << e.what() << std::endl;
            return 2;
        }
    }
}
