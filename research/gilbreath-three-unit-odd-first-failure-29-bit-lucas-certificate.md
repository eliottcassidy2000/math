# A 29-bit Lucas certificate for exactly three units of loss

**Proved.** On the wall of actual consecutive odd primes beginning at 3, an odd *first* failure of height h cannot have raw half-gap origin G=h+3 if G−1 has a prime divisor q≤536,870,914. This is an all-depth exclusion at that factor bound, not a check of the integer wall to 536 million rows. It advances the [26-bit result](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md) by a factor of eight in the factor cutoff. The odd two-unit route is different and [already excluded without a height cap](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure).

## The finite prefix certifies an infinite depth obstruction

Use the [Bertrand–Lucas reduction](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md), not a distribution conjecture. If an odd first failure loses exactly three units, the first payment of two is already excluded. On the first-payment-one route, a prime factor q of G−1 bounds the entrance to the even zero-toll plateau by q−2. The top parity on the terminal collar therefore satisfies the dyadic period equation at any power-of-two shift L≥q−2. In the finite comparison before the failure, the L-shift XOR of the actual top half-gap parity tape must then be zero or a translated single Lucas column. That shape cannot contain both 11 and 101: an odd Lucas degree never gives adjacent ones, a positive even degree gives adjacent pairs (with one fixed pairing phase) and cannot contain an isolated zero between two ones, and a constant tape does not give both.

Use just the largest shift below, L=2^29. The actual anchor XOR starts **1101**, so the two forbidden words start at offsets 0 and 1. They are visible after 536,870,916 half-gaps from the anchor. If the putative first failure is at least this deep, the reverse collar contradiction is immediate. For q>2^26+2 and a smaller depth, G≥q+1 exceeds the maximum half-gap 191 throughout the tested prefix. For q≤2^26+2 the earlier all-depth result covers the case. This union proves the new factor bound inclusive.

| shift L | first 11 | first 101 | half-gaps read | last prime | maximum half-gap | XOR read |
|---:|---:|---:|---:|---:|---:|---|
| 67,108,864 | 3 | 10 | 67,108,877 | 1,339,484,623 | 144 | 0001100111101 |
| 134,217,728 | 1 | 2 | 134,217,733 | 2,777,105,237 | 160 | 01101 |
| 268,435,456 | 2 | 11 | 268,435,470 | 5,750,079,359 | 177 | 00110000100101 |
| 536,870,912 | 0 | 1 | 536,870,916 | 11,891,268,539 | 191 | 1101 |

## Reproduction

Compile the following as C99 with optimization. Example final command: `./certificate 29 13800000000`. It segments odd integers; the repeating 3×5×7×11 wheel avoids most repeated marking, with its three relevant prime exceptions restored. The subsequent marks remove all remaining composites. Prime values and square products in the range checks use unsigned 64-bit arithmetic. The code replays the prior 26-bit certificate and the three new scales; an independent segmented JavaScript implementation also reproduced the 27-bit line.

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
#define W 1155
#define S (W*1024)
#define R 2048
static unsigned char mark[S], templ[S], base[160002], first[R], word[R+1];
static int ps[16000];
int main(int ac,char **av){
 int m=ac>1?atoi(av[1]):27;
 uint64_t L=1ULL<<m,lim=ac>2?strtoull(av[2],0,10):L*24+100000000ULL;
 if(lim>=25600000000ULL)return 4;
 int np=0;
 for(int d=3;(uint64_t)d*d<=lim;d+=2)if(!base[d]){
  if(d>11)ps[np++]=d;
  if((uint64_t)d*d<160002)for(int j=d*d;j<160002;j+=2*d)base[j]=1;
 }
 for(int j=0;j<W;j++){int a=5+2*j;templ[j]=(a%3==0||a%5==0||a%7==0||a%11==0);}
 for(int j=W;j<S;j+=W)memcpy(templ+j,templ,W);
 uint64_t i=0,last=3,maxgap=0;
 int pos11=-1,pos101=-1;
 for(uint64_t start=5;start<lim;start+=2*S){
  memcpy(mark,templ,S);
  uint64_t end=start+2*S;if(end>lim)end=lim;
  for(int z=0;z<np;z++){
   uint64_t p=ps[z],p2=p*p;if(p2>=end)break;
   uint64_t f=((start+p-1)/p)*p;if(f<p2)f=p2;if(!(f&1))f+=p;
   for(int j=(int)((f-start)/2);j<S;j+=(int)p)mark[j]=1;
  }
  for(int j=0;j<S;j++){
   uint64_t v=start+2ULL*j;
   if(v>=lim)break;
   if(mark[j]&&v!=5&&v!=7&&v!=11)continue;
   uint64_t h=(v-last)/2;if(h>maxgap)maxgap=h;last=v;
   if(i<R)first[i]=h&1;
   if(i>=L){
    int t=i-L;if(t>=R){fprintf(stderr,"enlarge window\n");return 2;}
    word[t]='0'+((h&1)^first[t]);
    if(t>=1&&pos11<0&&word[t-1]=='1'&&word[t]=='1')pos11=t-1;
    if(t>=2&&pos101<0&&word[t-2]=='1'&&word[t-1]=='0'&&word[t]=='1')pos101=t-2;
    if(pos11>=0&&pos101>=0){
     printf("{\"shift\":%"PRIu64",\"at11\":%d,\"at101\":%d,\"gaps\":%"PRIu64",\"last_prime\":%"PRIu64",\"max_half_gap\":%"PRIu64",\"word\":\"%s\"}\n",L,pos11,pos101,i+1,v,maxgap,word);return 0;
    }
   }
   i++;
  }
 }
 fprintf(stderr,"limit, counted %"PRIu64" gaps\n",i);return 3;
}

```

What remains: odd first failures from G=h+3 with G−1 having no prime divisor below the new cutoff, odd routes losing more than three units, and even first failures. An eventual all-scale certificate needs a prime-residue theorem, not an extrapolation from the table.
