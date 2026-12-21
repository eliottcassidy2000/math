# Thirty-two independently chosen appends on a million-prefix panel

Extend [Shannon's full eight-step scan](https://github.com/eliottcassidy2000/math/blob/426efc7d3a684a80de9f1c532265ee819255ad7a/research/shannon-gilbreath-million-prefix-81-power-eight-rectangles.md) from eight stages to **32**. Among the first **1,048,576 prime appends from 3**, every prefix with at least **9,376** older half-gaps passes all **80^32** ordered sequences of 32 hypothetical half-gaps, each independently in [1,80]. There are **1,039,201** such actual prefixes. This is a conditional-on-the-verified-binary-row finite certificate, not a renewal statement about indefinitely many future appends.

| Stage width W | Total depth 160+32W | Actual prefixes covered | Smallest all-phase mass | Largest input cap certified by this scan |
|---:|---:|---:|---:|---:|
| 256 | 8,352 | 1,040,225 | 64 | no panel-wide cap, since 65 is below the known old maximum 77 |
| 288 | 9,376 | 1,039,201 | 79 | 80 |
| 320 | 10,400 | 1,038,177 | 90 | 91 |
| 384 | 12,448 | 1,036,129 | 114 | 115 |

At W=288 the worst stage is k=30, at the actual prefix ending in prime **8,191,727**. The 32 minima are:
```
103, 104, 100, 98, 94, 98, 97, 95, 98, 93, 94, 95, 93, 91, 87, 88, 89, 86, 86, 86, 86, 84, 83, 85, 81, 81, 83, 82, 80, 80, 79, 80
```
An independent replay at **all 32 minimizing prefixes** sieved the most recent gaps in a segment, recomputed the old right edge by the submask transform, integrated k times with zero entering bits, and verified the same 32 minima. The implementation below also reproduces all eight minima in the earlier W=256,K=8 audit. The sharper per-prefix movable horizons from the earlier 130-prefix study are not contradicted by these uniform windows.

## Certificate and implementation

Use the independently verified old binary row 146, starting our first window at 160 to match the 32-bit storage. The old heights never exceed the largest previously seen half-gap, 77. For stage k use the actual future parity word as one solution to the original Pascal lift of order k. All hypothetical lifts differ by a homogeneous Pascal phase. The exact minimum over this affine fiber is the dyadic min-plus calculation in the earlier proof, using two weights per residue. Each window pays G−1 ones, so a new entering height at most G is binary by its end; zeros then leave it unchanged, and ones toggle it. Iterating proves the whole box of 32 inputs, without assuming the hypothetical inputs were actual primes.

The bit-sliced counter adds 32 independent bits in parallel for each stored word. Carries stay within each bit address (the variable `c` in `minimum` uses AND, then passes to the next binary digit of the counts). Decode the counts, merge residues modulo the next dyadic period for the stage and minimize by the ordered Pascal recursion. No permutation of raw inputs or random parity substitution is necessary.

Compile as C++17 with optimization. The arguments are window width, number of stages, number of original prime prefixes, and initial depth. To replay the principal row run with `288 32 1048576 160`.
```cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

int minimum(const uint32_t* a, int W, int k){
 if(k==0){int out=0;for(int i=0;i<W/32;i++)out+=__builtin_popcount(a[i]);return out;}
 int p=1;while(p<k)p*=2;
 uint32_t S[8]={};
 for(int i=0;i<W/32;i++){
    uint32_t x=a[i];int b=0;
    while(x){const uint32_t c=S[b]&x;S[b++]^=x;x=c;}
 }
 int z[32]={},o[32]={};
 for(int i=0;i<32;i++){int c=0;for(int b=0;(1<<b)<=W/32;b++)c|=((S[b]>>i)&1U)<<b;z[i&(p-1)]+=c;}
 for(int i=0;i<p;i++)o[i]=W/p-z[i];
 while(k&&k<p){
   const int h=p/2;
   if(k<=h){for(int i=0;i<h;i++){z[i]+=z[i+h];o[i]+=o[i+h];}}
   else{for(int i=0;i<h;i++){int a=z[i],b=o[i],c=z[i+h],d=o[i+h];
      z[i]=std::min(a+c,b+d);o[i]=std::min(a+d,b+c);}
      k-=h;
   }
   p=h;
 }
 int s=0;for(int i=0;i<p;i++)s+=k?std::min(z[i],o[i]):z[i];
 return s;
}

int main(int argc,char**argv){
 const int W=argc>1?std::atoi(argv[1]):384, K=argc>2?std::atoi(argv[2]):32,
           Q=argc>3?std::atoi(argv[3]):1048576, H=argc>4?std::atoi(argv[4]):160;
 if(H%32||H<0)return 4;
 if(W<32||W>2048||W%32||K<1||K>32||Q<H+K*W)return 1;
 const int D=H+K*W; const double q=Q+K+10.0;
 const int N=int(std::ceil(q*(std::log(q)+std::log(std::log(q)))))+20;
 std::vector<uint32_t>S((N>>6)+2),A(D/32);
 for(int i=3;i<=N/i;i+=2)if(!((S[i>>6]>>(i>>1&31))&1U))
   for(int j=i*i;j<=N;j+=2*i) S[j>>6]|=1U<<(j>>1&31);
 std::vector<int>P;
 for(int i=3;i<=N&&int(P.size())<Q+K;i+=2)if(!((S[i>>6]>>(i>>1&31))&1U))P.push_back(i);
 if(int(P.size())!=Q+K)return 2;
 int G=0;
 for(int i=0;i<Q;i++)G=std::max(G,(P[i+1]-P[i])/2);
 std::cout<<"base "<<P[Q]<<" maxgap "<<G<<" horizon "<<D<<"\n";
 std::vector<int>M(K,99999),at(K),checks(K);
 for(int j=0;j<Q+K-1;j++){
   uint32_t c=-uint32_t(((P[j+1]-P[j])/2)&1);
   for(auto &w:A){uint32_t z=w;z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;
      w=(z<<1)^c;c^=-uint32_t(z>>31);}
   for(int k=0;k<K;k++)if(j-k>=D-1&&j-k<Q){
      int m=minimum(A.data()+(H+k*W)/32,W,k);++checks[k];
      if(m<M[k]){M[k]=m;at[k]=j-k;}
   }
 }
 for(int k=0;k<K;k++){if(checks[k]!=Q-D+1)return 3;
    std::cout<<k<<" "<<M[k]<<" "<<at[k]<<" "<<P[at[k]+1]<<" "<<checks[k]<<"\n";}
}
```

## Eight-step rectangle on 31,995,649 prefixes

Run the same source with `512 8 32000000 256`. The [32-million audit](https://github.com/eliottcassidy2000/math/blob/aad55b580675bb1bbef4e1e0c34382b06b40575a/research/erdos-gilbreath-right-edge-32-million-sharp-247-248.md) supplies binary row 247 and the anchored wall, and the prime sieve also measures the maximum actual half-gap, 141. Using the windows [256+512k,256+512(k+1)) gives the eight global minima
```
190, 193, 194, 193, 192, 189, 190, 188
```
over **31,995,649** actual prefixes with at least 4,352 older gaps. Thus every one of those prefixes passes all **189^8** ordered sequences of eight hypothetical gaps from 1 through 189. The last prefix ends at 613,651,393. The worst stage is k=7 at prime 189,252,337. All eight minimizing witnesses were independently checked using the same direct submask-and-integrate replay described above. This more extensive eight-stage audit has a different prefix set and larger gap cap than the 32-stage audit on the first million.
