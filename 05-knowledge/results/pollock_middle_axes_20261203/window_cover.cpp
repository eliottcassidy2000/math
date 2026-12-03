// Verify a window of a four-term figurate sumset with a small fourth shift.
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using U = std::uint64_t;
using Words = std::vector<U>;

U value(U i, bool octa) {
    return octa ? i * (2*i*i+1)/3 : i*(i+1)*(i+2)/6;
}

U cover(U lo, U end, U shifts, const Words& coin) {
    // lo is a multiple of 64; end is exclusive and may be unaligned.
    const U overlap = coin[shifts]+64;
    const U start = lo > overlap ? (lo-overlap)/64*64 : 0;
    Words three((end-start+63)/64,0);
    for (size_t i=0; 3*coin[i]<end; ++i) {
        const U x=coin[i];
        size_t left=coin.size()-1, right=left;
        for (size_t j=i; x+2*coin[j]<end; ++j) {
            const U base=x+coin[j];
            while (left>j && base+coin[left-1]>=start) --left;
            left=std::max(left,j);
            while (right>j && base+coin[right-1]>=end) --right;
            for (size_t k=left; k<right; ++k) {
                const U bit=base+coin[k]-start;
                three[bit/64] |= U(1)<<(bit%64);
            }
        }
    }

    U holes=0;
    for (U pos=lo;pos<end;pos+=64) {
        const U mask=end-pos>=64 ? ~U(0) : (U(1)<<(end-pos))-1;
        U bits=three[(pos-start)/64];
        for (size_t i=1; i<=shifts && (bits&mask)!=mask; ++i) {
            const U offset=coin[i], word=offset/64;
            if (word>(pos-start)/64) break;
            const U j=(pos-start)/64-word, shift=offset%64;
            bits |= three[j]<<shift;
            if (shift && j) bits |= three[j-1]>>(64-shift);
        }
        holes+=__builtin_popcountll(mask&~bits);
    }
    return holes;
}

int main(int argc,char**argv) {
    if (argc!=7) {
        std::cerr<<"window_cover octa|tetra start end-inclusive shifts block-width threads\n";
        return 2;
    }
    const std::string kind=argv[1];
    const U lo=std::stoull(argv[2]), last=std::stoull(argv[3]);
    const U shifts=std::stoull(argv[4]), block=std::stoull(argv[5]);
    const unsigned threads=std::stoul(argv[6]);
    if ((kind!="octa" && kind!="tetra") || lo%64 || !block || block%64 ||
        last<lo || last>100000000000000ULL || !threads || threads>32) return 2;
    const bool octa=kind=="octa";
    Words coins={0};
    while(coins.back()<=last) coins.push_back(value(coins.size(),octa));
    if(shifts>=coins.size()-1) return 2;
    const U end=last+1, nb=(end-lo+block-1)/block;
    std::atomic<U> next{0}, holes{0};
    std::vector<std::thread> workers;
    for(unsigned t=0;t<threads;++t) workers.emplace_back([&] {
        for(;;) {
            const U b=next.fetch_add(1);
            if(b>=nb) break;
            const U first=lo+b*block;
            holes+=cover(first,std::min(first+block,end),shifts,coins);
        }
    });
    for(auto& w:workers) w.join();
    std::cout<<kind<<" ["<<lo<<", "<<last<<"] shift indices 0.."<<shifts
             <<" uncovered "<<holes.load()<<"\n";
    return holes.load()!=0;
}
