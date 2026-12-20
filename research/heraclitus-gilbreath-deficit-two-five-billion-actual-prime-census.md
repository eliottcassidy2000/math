# Depth nine, deficit two: score three occurs on actual consecutive primes

[Riemann's scan through 100 million](https://github.com/eliottcassidy2000/math/blob/680f53cab7fa5da7cf8c27f15f8e6d3d2a359dc8/research/riemann-gilbreath-depth-nine-deficit-two-actual-prime-census.md) had an observed maximum of two. An uncapped segmented scan through **5,000,000,000** finds one block with score **three**, first starting at 118,747,973. There are no higher scores among the 234,954,212 ten-gap windows in this range.

Here H is the **attained raw half-gap maximum**, M=H−1 the normalized cap, and the target apex is M−2=H−3. Endpoints are measured by min(l−1,r−1,H−l,H−r) for raw endpoint half-gaps l,r. The record is
```
118747973 118747987 118748027 118748033 118748039 118748041
118748087 118748089 118748093 118748099 118748107
```
Its half-gaps are (7,20,3,3,1,23,1,2,3,4), with raw cap 23, normalized cap 22, and apex 20. The normalized endpoints are 6 and 3, so the score is 3. These are consecutive primes, not just an admissible tuple. Its last difference rows are (1,1,1,1,21) → (0,0,0,20) → (0,0,20) → (0,20) → (20).

| Upper endpoint bound | Windows | Score 0 | Score 1 | Score 2 | Score 3 |
|---:|---:|---:|---:|---:|---:|
| 100,000,000 | 5,761,444 | 79 | 20 | 1 | 0 |
| 250,000,000 | 13,679,307 | 110 | 26 | 1 | 1 |
| 500,000,000 | 26,355,856 | 152 | 37 | 2 | 1 |
| 1,000,000,000 | 50,847,523 | 213 | 46 | 2 | 1 |
| 2,000,000,000 | 98,222,276 | 310 | 73 | 2 | 1 |
| 5,000,000,000 | 234,954,212 | 541 | 117 | 8 | 1 |

All counts are for the exact apex H−3. The test covers odd primes starting at 3, and uses no preset bound on H; the assertion on the histogram array guards against overflow, rather than excluding words. The finite result leaves the arithmetic-wheel score-six bound and Gilbreath's conjecture untouched.

## A literal shared motif in the first two record tapes

The earlier score-two tape and the new score-three tape have the same eight-entry suffix (3,3,1,H,1,2,3,4), and both have second entry H−3. Holding that backbone fixed gives a small exact chart:
```
(a,H−3,3,3,1,H,1,2,3,4),  H≥16, a in {3,7,9}.
```
Each chart word has ninth difference H−3: the leftmost entries at depths 6,7,8 are zero and the depth-eight suffix gives H−3. This may be checked by the affine recurrence in the compact replay below (slopes and their values at H=16 have the same weak sign at every subtraction, so it verifies every H≥16). These three branches have scores 2,3,3 respectively. The late record lies in the a=7 branch, while the earlier a=3,H=8 tape simply falls below the eventual chart range.

In the a=7 branch, **all-prime admissibility holds exactly for H≡5 or 8 mod 15**: modulo 3 require H≡2, modulo 5 require H≡0 or 3, and 7 and 11 always leave a miss. Indeed the eleven offsets are partial sums of twice the half-gaps; the finite loop below exhausts their residues through 11. Larger primes cannot have all residues covered by eleven offsets. This arithmetic description is not a proof of actual recurrence of the record.

```javascript
const off = (a,H)=>[a,H-3,3,3,1,H,1,2,3,4].reduce((S,x)=>(S.push(S.at(-1)+2*x),S),[0]);
for(const a of [3,7,9]){
 let f=[[0,a],[1,-3],[0,3],[0,3],[0,1],[1,0],[0,1],[0,2],[0,3],[0,4]];
 while(f.length>1)f=f.slice(1).map(([m,b],i)=>{
   let u=f[i][0]-m,v=f[i][1]-b;
   if(u<=0&&16*u+v<=0)return[-u,-v];
   if(u>=0&&16*u+v>=0)return[u,v];
   throw Error("sign change");
 });
 if(f[0].join()!=="1,-3")throw Error("apex");
}
for(let h=0;h<1155;h++){
 const ok=[3,5,7,11].every(p=>new Set(off(7,h).map(x=>(x%p+p)%p)).size<p);
 if(ok!==([5,8].includes(h%15)))throw Error(h);
}
```

## Segmented sieve and replay

Compile with `cc -O3 -Wall census.c -lm -o census` and run `./census 5000000000`. The running ten-gap register crosses every segment boundary unchanged. The parity prefilter is exact: Lucas row 9 reads positions 0,1,8,9 mod 2. An intermediate row whose maximum falls below the target is also safe to discard because absolute differences of nonnegative entries cannot regain that height.

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define S (1<<20)
#define MAXHALFCAP 8192
static unsigned char a[S];
static uint64_t hist[MAXHALFCAP], caps[MAXHALFCAP];
static int g[20],fold[10];
static int min(int a,int b){return a<b?a:b;}

static void snapshot(uint64_t lim,uint64_t odd,uint64_t windows,int best){
 printf("checkpoint end<=%"PRIu64" odd-primes=%"PRIu64" windows=%"PRIu64" best=%d",lim,odd,windows,best);
 for(int i=0;i<=best;i++)printf(" %"PRIu64,hist[i]);
 printf("\n");fflush(stdout);
}

int main(int argc,char **argv){
 uint64_t N=argc>1?strtoull(argv[1],NULL,10):2000000000ULL, lim=(uint64_t)sqrt((double)N);
 while((lim+1)*(lim+1)<=N)lim++;
 while(lim*lim>N)lim--;
 unsigned char *s=calloc(lim+1,1);int *pr=calloc(lim+1,sizeof(int)),np=0;
 for(uint64_t p=3;p<=lim;p+=2)if(!s[p]){
  pr[np++]=p;
  if(p*p<=lim)for(uint64_t j=p*p;j<=lim;j+=2*p)s[j]=1;
 }
 uint64_t end=3, odd=1,windows=0;int cur=0,filled=0,best=-1;
 uint64_t targets[]={100000000ULL,250000000ULL,500000000ULL,1000000000ULL,2000000000ULL,5000000000ULL,10000000000ULL,20000000000ULL,50000000000ULL,100000000000ULL,UINT64_MAX};
 int cp=0;
 for(uint64_t lo=5;lo<=N;){
  uint64_t cap=targets[cp]<N?targets[cp]:N;
  uint64_t last=cap<lo+2*(S-1)?cap:lo+2*(S-1);
  int count=(last-lo)/2+1;
  memset(a,0,count);
  uint64_t hi=lo+2*(count-1);
  for(int k=0;k<np;k++){
   uint64_t p=pr[k],base=p*p;
   if(base>hi)break;
   uint64_t q=((lo+p-1)/p)*p;if(q<base)q=base;if(!(q&1))q+=p;
   for(uint64_t j=(q-lo)/2;j<(uint64_t)count;j+=p)a[j]=1;
  }
  for(int j=0;j<count;j++)if(!a[j]){
   uint64_t p=lo+2*(uint64_t)j;int h=(p-end)/2;end=p;odd++;
   g[cur]=g[cur+10]=h;
   if(++cur==10)cur=0;
   if(filled<10&&++filled<10)continue;
   windows++;
   int H=0;for(int i=0;i<10;i++)if(H<g[cur+i])H=g[cur+i];
   int t=H-3;
   if(t<0||((t^g[cur]^g[cur+1]^g[cur+8]^g[cur+9])&1))continue;
   for(int i=0;i<10;i++)fold[i]=g[cur+i];
   for(int m=9;m>0;m--){
    int mmax=0;for(int i=0;i<m;i++){
     int x=abs(fold[i]-fold[i+1]);fold[i]=x;if(x>mmax)mmax=x;
    }
    if(mmax<t)goto nextprime;
   }
   if(fold[0]!=t)continue;
   int l=g[cur],r=g[cur+9],score=min(min(l-1,r-1),min(H-l,H-r));
   assert(score>=0&&score<MAXHALFCAP&&H<MAXHALFCAP);
   hist[score]++;
   if(score>=best){
    if(score>best){
     best=score;memset(caps,0,sizeof caps);
     unsigned width=0;for(int i=0;i<10;i++)width+=2*g[cur+i];
     printf("record score=%d start=%"PRIu64" end=%"PRIu64" raw_cap=%d tape:",score,p-width,p,H);
     for(int i=0;i<10;i++)printf(" %d",g[cur+i]);
     puts("");fflush(stdout);
    }
    caps[H]++;
   }
   nextprime: ;
  }
  lo=hi+2;
  if(lo>cap){snapshot(cap,odd,windows,best);cp++;}
 }
 printf("final record cap counts");for(int i=0;i<MAXHALFCAP;i++)if(caps[i])printf(" %d:%"PRIu64,i,caps[i]);puts("");
 free(pr);free(s);return 0;
}
```
