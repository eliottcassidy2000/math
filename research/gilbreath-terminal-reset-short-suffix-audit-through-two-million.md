# Short suffixes certify terminal reset through prime 1,999,993

The [exact whole-interval criterion](https://github.com/eliottcassidy2000/math/blob/3ce14f24e9ee0b74b7a67e1493681cbf400b1d65/research/gilbreath-terminal-reset-exact-completeness-and-last-height-three-hole.md) asks whether each even right-edge driver is at most one plus the sum of its successors. On actual prime prefixes this can be checked with a short suffix.

Let G be the largest ordinary prime gap already inside the fixed prefix. Every positive-depth entry is at most G: this is true on the first difference row by definition, and `|x−y|≤max(x,y)` for nonnegative entries, so it propagates. Start at the leading-wall end of the right edge with a budget of 1, testing one driver and adding it to the budget. Stop once the running budget is at least G. Every remaining untested inequality is then certified by the bound, since its budget can only increase. The cutoff needs no prediction about any incoming gap. Computing the right edges themselves is still quadratic in the number of prefixes in this replay; only the inequality tests have been compressed.

The C replay checks every actual append of the initial primes below 2,000,000. Both the whole reset condition and the next-prime cap pass through depth **148,932**, endpoint **1,999,993**. It also independently checks each authentic wall height is 1. The largest prior-gap bound encountered is 132. Exactly **16,438,012** suffix tests are executed rather than testing all roughly 11.1 billion separate inequalities. At any single depth, **at most 193 right-edge entries** needed inspection, with the maximum at depth 114,327 (endpoint 1,502,269). This is an empirical cutoff on inspection width, not a theorem that 193 suffices at unbounded depth.

For depths at least 16 in this finite range the largest realized fraction of the available gap budget is 6/14, at endpoint 59. This gives a quantitative slack check, not a uniform analytic bound. See also [Littlewood's independent uncompressed census through 1,499,977](https://github.com/eliottcassidy2000/math/blob/3bd4b035410248f060c582bda9a6a06712edf644/research/littlewood-gilbreath-terminal-reset-actual-primes-through-1499977.md).

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char **argv){
  int lim=argc>1?atoi(argv[1]):2000000;
  uint8_t *s=calloc(lim,1); int *p=malloc((size_t)lim*sizeof(int)); int *R=calloc(lim,sizeof(int)),n=0;
  if(!s||!p||!R)return 2;
  for(int i=2;i<lim;++i)if(!s[i]){p[n++]=i;if((int64_t)i*i<lim)for(int j=i*i;j<lim;j+=i)s[j]=1;}
  int64_t S=2, tests=0, maxcap=0;int gmax=1,worst=0,depth=0,ratioNum=0,ratioDen=1,ratioD=0; R[0]=2;
  for(int d=1;d<n;++d){
    int g=p[d]-p[d-1];
    if(p[d]>S+1){fprintf(stderr,"next prime fails %d %d\n",d,p[d]);return 1;}
    int bound=1,k=0;
    for(int i=d-1;i>=1&&bound<gmax;--i){const int a=R[i];++k;if(a>bound){fprintf(stderr,"deficient %d %d\n",d,i);return 1;}bound+=a;}
    tests+=k;if(k>worst){worst=k;depth=d;}
    if(g>gmax)gmax=g;
    int t=p[d];int64_t T=t;
    for(int j=0;j<d;++j){int w=t-R[j];R[j]=t;t=abs(w);T+=t;}
    if(t!=1){fprintf(stderr,"wall fails %d %d\n",d,t);return 1;}
    R[d]=t;
    int cap=(int)(S+1-p[d-1]); if(d>=16&&(int64_t)g*ratioDen>(int64_t)ratioNum*cap){ratioNum=g;ratioDen=cap;ratioD=d;}
    if(cap>maxcap)maxcap=cap;
    if(!(d%20000))fprintf(stderr,"depth %d prime %d edge sum %lld\n",d,p[d],(long long)T);
    S=T;
  }
  printf("count %d depth %d last %d max_gap %d suffix_tests %lld max_suffix_width %d at depth %d, next_gap_fraction %d/%d at depth %d prime %d, final_edge_sum %lld, max_capacity %lld\n",n,n-1,p[n-1],gmax,(long long)tests,worst,depth,ratioNum,ratioDen,ratioD,p[ratioD],(long long)S,(long long)maxcap);
  free(s);free(p);free(R);return 0;
}

```

Compile with `cc -O3 -std=c11` and run with argument `2000000`. A successful run reports the last prime, count and suffix audit statistics; either failed condition exits with a nonzero code.
