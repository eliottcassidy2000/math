# An exact clipped-edge audit through ten billion

Both anchored terminal-reset inequalities and the genuine Gilbreath wall pass at every append through **9,999,999,967**, depth **455,052,509**. This is a new range for the two **reset conditions**, not a new record for direct verification of Gilbreath's conjecture: [Odlyzko's computation](https://doi.org/10.1090/S0025-5718-1993-1182247-7) already verified the conjecture much farther.

The longest nonbinary prefix on any off-wall right edge was **328** entries, at prime **4,302,414,703**. The deepest budget witness used **340** positions, at **4,302,414,317**. The audit stores only a clipped parity word and the exact nonbinary prefix, never an edge whose size grows with the append depth. The old edge after the nonbinary prefix is proved binary by induction, rather than assumed or reconstructed at every address.

## Integer audit from one shallow budget

As in the [packed right-edge method](https://github.com/eliottcassidy2000/math/blob/8dbcd193f68d1d90267ef5d81b87a40ed8351147/research/gilbreath-actual-prime-reset-packed-pascal-tail.md), divide the off-wall entries by two and call the result a_j. Let A be their whole sum. The endpoint gap g in half units and the reset inequalities pass iff both g and every 2a_j + sum_{i<j} a_i are at most A+1. In fact the latter comparisons are automatic at any a_j≤1, because A includes a_j and all earlier terms. Thus only genuinely nonbinary cells need explicit suffix tests.

Retain the exact prefix through the last a_j>1, its sum and its largest test value D. For the missing part of A, use just a shallow parity prefix of the **proved binary** remainder. Its ones give a lower bound A₀ on A, without visiting the complete remainder. If max(g,D)≤A₀+1, both reset conditions follow. If the budget is short or a hot value crosses the storage boundary, the program stops uncertified rather than assuming it is safe. This differs from the [sparse Lucas collar scan](https://github.com/eliottcassidy2000/math/blob/67040f0a1dd42b9ad4d14b7109757e3bdee1d060/research/gilbreath-actual-prime-reset-sparse-lucas-audit-through-ten-million.md) in how it verifies **all** suffix comparisons: no backwards scan from the wall and no deep address reads are needed.

The next prefix is also exact. Process the old scalar prefix and any remaining hot carry by v↦|v−a_j|. After passing the final old hot cell, once v≤1 all remaining old cells and the carry are binary and stay binary by XOR. Their values need not be produced. The last unit at the wall therefore takes 2v in {0,2} to 1. From the base prefix (2,3) this proves the state invariant. A separate full integer edge update compared every retained parity and every hot cell, and confirmed that all omitted cells were binary at every append through 249,989.

## Relation to the parity-only gap test

Even without knowing the remainder is binary, a shallow right-edge entry with half-height parity 1 contributes at least one to A. This checks only the inequality on the next prime, not the suffix tests. Independently, I verified this parity-only inequality also through 9,999,999,967, with sharp shallow depth **361** at 5,893,180,453. It extends the [224-row parity-only census to 100 million](https://github.com/eliottcassidy2000/math/blob/a6556b50b07e5f226afcacc9d125d3a30bd65231/research/fermat-gilbreath-next-prime-cap-from-224-local-parity-bits-through-100-million.md). The parity comes from a Pascal transform of the reversed residues (p−1)/2 mod 2 of consecutive odd primes; absolute values do not affect parity. Neither the measured hot width nor the measured budget width is a uniform bound.

## C replay of the exact integer audit

Compile with e.g. `cc -O3 -march=native -Wall -Wextra -Werror audit.c -o audit`. A segmented sieve supplies all odd primes. The row-zero bit is the last prime's quotient bit; positive row indices are the off-wall half-height parities. Six 64-bit words suffice in this range; the bound `WORDS` can be increased independently of the sieve. The recurrence is causal from the shallow rows, so clipping does not alter any retained bit.

```c
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#include <limits.h>
#ifndef N
#define N UINT64_C(10000000000)
#endif
#ifndef WORDS
#define WORDS 6
#endif
#define BLOCK 1048576
#define ROOT 100001
static uint64_t px(uint64_t x){x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;x^=x<<32;return x;}
int main(void){
 if(N>(uint64_t)ROOT*ROOT)return 2;
 unsigned char *C=malloc(BLOCK);
 unsigned char base[ROOT]={0};unsigned primes[ROOT/2];int k=0;
 for(int p=3;p<ROOT;p+=2)if(!base[p]){
  primes[k++]=p;if(p<=ROOT/p)for(int q=p*p;q<ROOT;q+=2*p)base[q]=1;
 }
 if(!C)return 2;
 uint64_t r[WORDS]={1},old=3,nodd=1,checks=0,pmax=0,hotat=0,coolat=0;
 int A[64*WORDS]={0},hot=0,hotSum=0,def=0,maxDepth=0,hotPeak=0,coolPeak=0;
 for(uint64_t lo=5;lo<N;lo+=2ULL*BLOCK){
  int size= (N-lo+1)/2 < BLOCK ? (int)((N-lo+1)/2) : BLOCK;
  memset(C,0,size);
  for(int i=0;i<k;i++){
   uint64_t p=primes[i],start=p*p;
   if(start>=lo+2ULL*size)break;
   if(start<lo){start=((lo+p-1)/p)*p;if(!(start&1))start+=p;}
   for(uint64_t x=(start-lo)/2;x<(unsigned)size;x+=p)C[x]=1;
  }
  for(int i=0;i<size;i++)if(!C[i]){
   uint64_t q=lo+2ULL*i, span=nodd-1;
   if(q-old>(uint64_t)INT_MAX/(128*WORDS))return 2;
   int gap=(int)(q-old)/2;
   int left=(gap>def?gap:def)-hotSum-1, depth=hot;
   for(int j=hot>>6;j<WORDS&&left>0&&64ULL*j<nodd;j++){
    uint64_t x=r[j];int count=nodd-64ULL*j<64?(int)(nodd-64ULL*j):64;
    if(count<64)x&=(UINT64_C(1)<<count)-1;
    int b=hot+1-64*j;
    if(b>=64)x=0;else if(b>0)x&=~((UINT64_C(1)<<b)-1);
    int m=__builtin_popcountll(x);
    if(m<left){left-=m;continue;}
    while(left>1){x&=x-1;--left;}
    depth=64*j+__builtin_ctzll(x);left=0;
   }
   if(left){printf("UNCERTIFIED budget %" PRIu64 " gap=%d hot=%d def=%d remaining=%d\n",q,gap,hot,def,left);return 1;}
   if(depth>maxDepth){maxDepth=depth;pmax=q;}
   int j=0, v=gap, nh=0, sum=0, ns=0, nd=0;
   while((uint64_t)j<span&&(j<hot||v>1)){
    if(j+1>=64*WORDS){printf("UNCERTIFIED cooling %" PRIu64 "\n",q);return 1;}
    int h=j<hot?A[j]:(int)((r[(j+1)>>6]>>((j+1)&63))&1);
    A[j]=v;
    if(v>1){nh=j+1;ns=sum+v;if(sum+2*v>nd)nd=sum+2*v;}
    sum+=v;v=abs(v-h);++j;
   }
   if((uint64_t)j==span&&v>1){printf("WALL %" PRIu64 " height=%d\n",q,2*v-1);return 1;}
   hot=nh;hotSum=ns;def=nd;
   if(hot>hotPeak){hotPeak=hot;hotat=q;}
   if(j>coolPeak){coolPeak=j;coolat=q;}
   checks++;
   uint64_t carry=(q>>1)&1;
   for(int j=0;j<WORDS&&64ULL*j<nodd+1;j++){uint64_t p=px(r[j]);r[j]=(p<<1)^(0-carry);carry^=p>>63;}
   old=q;nodd++;
  }
 }
 printf("last=%" PRIu64 " appends=%" PRIu64 " maxBudgetDepth=%d at=%" PRIu64 " maxHot=%d at=%" PRIu64 " maxScalar=%d at=%" PRIu64 "\n",
        old,checks,maxDepth,pmax,hotPeak,hotat,coolPeak,coolat);
 free(C);return 0;
}
```

Result:
```
last=9999999967 appends=455052509 maxBudgetDepth=340 at=4302414317 maxHot=328 at=4302414703 maxScalar=328 at=4302414703
```
