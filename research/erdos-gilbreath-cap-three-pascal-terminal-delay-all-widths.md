# A dyadic terminal delay at cap three, in every width

[Hardy's cap-two terminal test](https://github.com/eliottcassidy2000/math/blob/b6f3e8276bff43cc9ca99ede51eda0dbbc18e6a7/research/hardy-gilbreath-terminal-only-cap-two-exact-suffix.md) has worst shortest failure length k−1 at width k. At cap three define q to be the least power of two at least k, where k≥2. The diagonal
```
v = (3, 1, 1, ..., 1)   (k entries)
```
has **shortest bad binary suffix of length q−1**, namely q−1 zeros. Its first nonzero suffix bit, if supplied before q−1 zeros have elapsed, instead sends it into the permanently terminal-safe cap-two class. Thus the longest necessary lookahead jumps at k=2^r+1, where it is at least 2^(r+1)−1=2k−3. This shows a genuine width-dependent penalty from permitting magnitude three. It extends the finite long-delay examples in [Weil's unrestricted-height census](https://github.com/eliottcassidy2000/math/blob/dc7f8457e8139fc49d02dbe81ad65d13c2c9e42c/research/weil-gilbreath-terminal-only-binary-tail-certificate.md), without claiming an unrestricted-height upper bound.

## Exact trajectory

Use zero-based column indices. After t zero inputs, set b=2^v₂(t+1). The first coordinate is still 3, the following coordinates with 1≤i<b have value 2, and the coordinates with i≥b are binary. For the latter, their value is 1 exactly when i AND t is zero. This is a simultaneous formula for each finite truncation.

Parity starts at all ones and a zero-input fold takes the inclusive prefix XOR. Its coefficient at i after t steps is binom(t+i,t) mod 2; the no-carry rule is i AND t=0. To prove the magnitude part:

* If t is odd, b≥2. Folding from the leading 3 through the old run of 2s gives a run of 1s. At i=b the old parity bit is 1 (the first zero bit of t occurs there), so the new value is 0. From then on the inputs and current height are binary. The next step has no nonleading 2, as t+1 is even.
* If t is even, b=1 and every other coordinate is already binary. The first old 1 after the leading 3 is at i=1, producing a 2. The next old 1 is at i=2^v₂(t+2): it is the smallest index greater than 1 sharing no bit with t. All intervening inputs are zero, so the 2 persists exactly through that block. The next 1 reduces it to 1, and the remaining tail stays binary.

If a bit 1 arrives before failure, the updated leading coordinate is 2. If b≥2, the old block of 2s alternates new 0s and 2s and ends in 0, so the old 1 at i=b produces a new 1. At such a pre-failure state b≤k−1, so this coordinate exists. If b=1, the old 1 at i=1 already gives a new 1. In either case the entire new vector is cap two, and its rightmost nonzero is 1. Hardy's invariant then ensures terminal safety for all continuations.

## Finite cap-three census

Reverse BFS from states with last entry 2 or 3 gives exact shortest bad suffix lengths and the universal safe set in the entire cap-three cube (no assumption of realizability by prime folds). The worst delays at widths 1 through 11 are `0,1,3,3,7,7,7,7,15,15,15`: the displayed family is optimal on those widths. The universal safe counts are `2,5,15,59,218,909,3741,15255,60225,242638,976599`. The theorem above is an all-width **lower** bound; the data do not prove an all-width upper bound.

```js
function census(k){
 const N=1<<(2*k),S=new Int8Array(N).fill(-1),head=new Int32Array(N).fill(-1),prev=new Int32Array(2*N),Q=new Int32Array(N);let a=0,b=0;
 for(let x=0;x<N;x++){
  for(let t=0;t<2;t++){let z=t,y=0;for(let j=0;j<2*k;j+=2){z=Math.abs(z-(x>>j&3));y|=z<<j;}const i=2*x+t;prev[i]=head[y];head[y]=i;}
  if(x>>(2*k-2)>1){S[x]=0;Q[b++]=x;}
 }
 let max=0;while(a<b){const x=Q[a++];for(let p=head[x];p>=0;p=prev[p]){const y=p>>1;if(S[y]===-1){S[y]=S[x]+1;Q[b++]=y;max=Math.max(max,S[y]);}}}
 return {k,n:N-b,max};
}
const expected=[2,5,15,59,218,909,3741,15255,60225,242638,976599];
for(let k=1;k<=11;k++){
 const {n,max}=census(k);
 if(n!==expected[k-1]||max!==(1<<Math.ceil(Math.log2(k)))-1)throw Error(k);
}
```

This is a terminal-only binary suffix statement. It does not assert any such diagonal is realized by consecutive primes or solve Gilbreath renewal.

## Larger exact census by on-demand inverse transitions

The delay family was also independently proved [by Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/bf7345d62f142ee679293d4dfabe37b4d759ab1c/concepts/marked-path-jet-comparison/gilbreath-cap-three-sharp-dyadic-delay-family.md). An exact reverse search now extends the cap-three census to **width 16**:

| Width | Universally safe rows | Worst shortest failing suffix |
|---:|---:|---:|
| 12 | 3,919,936 | 15 |
| 13 | 15,702,293 | 15 |
| 14 | 62,858,179 | 15 |
| 15 | 251,514,026 | 15 |
| 16 | 1,006,173,424 | 15 |

At width 16 the universe has 4,294,967,296 rows. Of the 2,147,483,648 that pass at the empty suffix, 715,827,883 already fail after one bit (agreeing with [Weil's one-bit formula](https://github.com/eliottcassidy2000/math/blob/ef0754cd3fa87d549bb85e8e85c8fc06e7c2a76d/research/weil-gilbreath-cap-three-terminal-suffix-dyadic-delay.md)) and 1,006,173,424 are universally safe. Unlike a stored reverse graph, this replay needs only three bitsets on the half of states that pass at the empty suffix. They track visited states and the current and next exact distance layers.

For a target output y and entering bit b, independently solve each inverse equation x_i=y_(i−1)±y_i, keeping both signs if both lie in [0,3]; at i=0 the previous output is b. The two choices, when both exist, differ by toggling the high bit of a 2-bit digit. A four-digit lookup therefore yields a base and optional high-bit mask, or says no inverse exists. Enumerate optional submasks to recover all predecessors, omitting those already bad before reading a bit. Padded trailing zeros in a partial lookup are always invertible and are discarded. Starting with every bad empty suffix and expanding exactly one inverse step per layer proves both the census and the shortest failure distances.

Compile as C++17 and pass the width as an integer, e.g. `16`. The general upper bound beyond width 16 remains unproved.

```cpp
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <utility>

struct Pair{int base;unsigned flips;};
Pair T[4][256];
void init(){
 for(unsigned b=0;b<4;b++)for(unsigned y=0;y<256;y++){
   unsigned a=b,flip=0,x=0;bool ok=true;
   for(int i=0;i<8;i+=2){unsigned z=(y>>i)&3, s=a+z;
     if(s<4){x|=s<<i;if(z&&a>=z)flip|=(s^(a-z))<<i;}
     else if(a>=z)x|=(a-z)<<i;
     else{ok=false;break;}a=z;
   }
   T[b][y]={ok?int(x):-1,flip};
 }
}
int main(int argc,char **argv){
 int k=argc>1?std::atoi(argv[1]):12;if(k<1||k>16)return 2;
 init();
 uint32_t lim=1u<<(2*k-1), inmask=(lim<<1)-1;
 std::vector<uint64_t>seen((lim+63)>>6);
 std::vector<uint64_t>cur(seen.size()),next(seen.size());size_t added=0,removed=0;
 auto preds=[&](uint32_t y){
   for(unsigned b=0;b<2;b++){
     unsigned base=0,flips=0;
     bool okay=true;
     for(int j=0;j<2*k;j+=8){
       const unsigned o=(y>>j)&255;
       const Pair t=T[j?(y>>(j-2))&3:b][o];
       if(t.base<0){okay=false;break;}
       base|=unsigned(t.base)<<j;flips|=t.flips<<j;
     }
     if(!okay) continue;
     base&=inmask;flips&=inmask;
     // Each coordinate can flip only its 2-bit-place high bit.
     if(flips&lim){flips^=lim;base&=~lim;}
     else if(base&lim)continue;
     for(unsigned s=flips;;s=(s-1)&flips){
       const unsigned x=base^s;
       if(!(seen[x>>6]>>(x&63)&1ULL)){seen[x>>6]|=1ULL<<(x&63);next[x>>6]|=1ULL<<(x&63);++added;}
       if(!s)break;
     }
   }
 };
 for(uint32_t y=lim;;y++){preds(y);if(y==inmask)break;}
 int depth=0;
 while(added){
  ++depth;removed+=added;std::printf("layer %d visited %zu\n",depth,removed);std::fflush(stdout);
  cur.swap(next); added=0;
  for(size_t i=0;i<cur.size();i++){for(uint64_t m=cur[i];m;m&=m-1)preds(uint32_t((i<<6)+__builtin_ctzll(m)));cur[i]=0;}
 }
 std::printf("k %d safe %zu delay %d\n",k,size_t(lim)-removed,depth);
}

```
