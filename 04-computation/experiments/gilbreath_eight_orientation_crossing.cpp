// Odd-only segmented sieve, packed subset XOR, then tiny integer cones.
// Argument e tests all endpoints 0 <= N < 2^e.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
using U = unsigned long long;
static void check(bool yes) { if (!yes) throw std::runtime_error("certificate failed"); }

static void pascal(std::vector<U>& a) {
    for (auto &x : a) {
        x ^= (x & 0x5555555555555555ULL) << 1;
        x ^= (x & 0x3333333333333333ULL) << 2;
        x ^= (x & 0x0f0f0f0f0f0f0f0fULL) << 4;
        x ^= (x & 0x00ff00ff00ff00ffULL) << 8;
        x ^= (x & 0x0000ffff0000ffffULL) << 16;
        x ^= x << 32;
    }
    for (U h=1; h<a.size(); h*=2)
        for (U i=0; i<a.size(); i+=2*h)
            for (U j=i; j<i+h; ++j) a[j+h] ^= a[j];
}

static void diff(std::vector<int>& v) {
    for (U j=1; j<v.size(); ++j) v[j-1] = std::abs(v[j]-v[j-1]);
    v.pop_back();
}

int main(int argc, char** argv) {
    if (argc!=2) return 2;
    int e=std::atoi(argv[1]);
    if (e<12 || e>30) return 2;
    U n=U(1)<<e, count=0, prev=3;
    std::vector<U> w(n/64);
    std::vector<int> head;
    int run=0, longest=0;
    constexpr int root=1<<18;
    std::vector<int> small;
    std::vector<char> live(root+1, 1);
    for (int i=2;i<=root;++i) if (live[i]) {
        if (i>2) small.push_back(i);
        if (i<=root/i) for (int j=i*i;j<=root;j+=i) live[j]=0;
    }
    constexpr U size=1<<19;
    live.resize(size);
    std::vector<int> records, cores;
    for (U lo=5; count<n; lo+=2*size) {
        U hi=lo+2*size;
        check(hi <= (U(1)<<36));
        std::fill(live.begin(), live.end(), 1);
        for (U p : small) {
            if (p*p>=hi) break;
            U a=std::max(p*p, ((lo+p-1)/p)*p);
            if (!(a&1)) a+=p;
            for (U i=(a-lo)/2;i<size;i+=p) live[i]=0;
        }
        for (U i=0; i<size && count<n; ++i) if (live[i]) {
            U q=lo+2*i, gap=(q-prev)/2;
            if (count<4096) head.push_back(int(gap));
            w[count/64] |= (gap&1)<<(count%64);
            run=(gap%4==2 ? run+1 : 0);
            longest=std::max(longest,run);
            prev=q;
            ++count;
            if (count>=4096 && !(count & (count-1))) {
                std::printf("gaps=%llu endpoint=%llu core=%d\n",count,prev,longest);
                if (count==1048576) check(prev==16290089 && longest==10);
                std::fflush(stdout);
                cores.push_back(longest);
            }
        }
    }
    pascal(w);
    auto bit=[&](U i) { return int((w[i/64]>>(i%64)) & 1); };
    auto direct=head;
    for (U i=0; i<head.size(); ++i) {
        check((direct[0]&1)==bit(i));
        diff(direct);
    }
    int zeros=0, best=0;
    U at=0, ones=0;
    for (U k=0;k<w.size();++k) {
        U x=w[k];
        ones+=__builtin_popcountll(x);
        int tail=0;
        while (x) {
            int pos=__builtin_ctzll(x);
            zeros+=pos-tail;
            if (zeros>best) {best=zeros; at=64*k+pos-1;}
            zeros=0;
            tail=pos+1;
            x &= x-1;
        }
        zeros+=64-tail;
        if (zeros>best) {best=zeros; at=64*k+63;}
        if (k>=63 && !((k+1)&k)) {
            std::printf("wall=%llu longest=%d ends=%llu ones=%llu\n",64*(k+1),best,at,ones);
            records.push_back(best);
        }
    }
    check(records.size()==cores.size());
    for (U k=0;k<records.size();++k) {
        U length=U(1)<<(12+k);
        int a=records[k], r=cores[k];
        std::printf("e=%llu ",k+12);
        while (r>=2) {
            auto row=head;
            check(r<int(row.size()));
            for (int j=0;j<r;++j) diff(row);
            int i=a;
            while (i<int(row.size()) && row[i]%3==0) ++i;
            check(i<int(row.size()) && U(i+r)<length);
            std::printf("(A=%d,R=%d,i=%d,value=%d) ",a,r,i,row[i]);
            length=i+r;
            a=r=run=zeros=0;
            for (U j=0;j<length;++j) {
                zeros=bit(j)?0:zeros+1;
                run=head[j]%4==2 ? run+1:0;
                a=std::max(a,zeros);
                r=std::max(r,run);
            }
        }
        std::printf("remaining=%llu core=%d\n",length,r);
    }
}
