# Two physical selector banks at width 8192

**Actual-prime result.** If the first nonbinary wall cell of the consecutive-odd-prime half-gap array occurred at depth d≥134,482,470, its last earlier 1 would be at depth s≥67,108,864. Its full terminal collar would contain at least **260,401,513 actual odd cells**, for **either** parity of the final height. These are necessary conditions, not checks of the integer wall to that depth or a proof of Gilbreath.

## Prime receipts

Use the [two-selector test for physical ribbons](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md). At width P, the pure rows sample prime half-gap parity at offsets 2Pi+j. The other rows XOR the same sample with its shift by P. Each bank is checked in **every** start phase modulo 2P, separately. With the final ragged block withheld, one of the two selectors kills the sole missing high Newton degree, irrespective of its parity, so each surviving physical ribbon has full column rank.

| P | pure cutoff | XOR cutoff | last prime sieved | full-rank s lower bound |
|---:|---:|---:|---:|---:|
| 2,048 | 8,430,422 | 8,440,122 | 154,045,337 | 4,194,304 |
| 4,096 | 33,670,712 | 33,675,955 | 656,122,879 | 16,777,216 |
| 8,192 | 134,482,470 | 134,451,873 | 2,800,627,603 | 67,108,864 |

The final cutoff is the larger of the two per row. At P=8192, the worst pure phase is 10790 and needs 8208 paired rows; the worst XOR phase is 4769 and needs 8206. These are cutoff-maximizing phases, not a comparison of rankings of every individual start. For the s bound, take the width-P, age-zero ribbon: full rank requires at least P complete rows, of which there are floor(s/P). The new ranks at 2048 were also reproduced by the original JavaScript sliding elimination.

## Exact mass in the smallest tiles

Use the [disjoint Sierpiński subdivision](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md): one triangle of width P, and 3^j exterior triangles of width P/2^(j+1). The rank of each physical ribbon of width w supplies a basis of w actual top tapes. The previous [Steinhaus lower bound](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-collar-rank-steinhaus-basis-mass-ten-ninths.md) is B(w)=max(w²,2w²−13w/2+3) for even w≥12, and w² for the smaller widths here.

For widths 1,2,4,8,16, the exact least total weights of Steinhaus bases are **1,4,17,83,439**. Enumerate nonzero top tapes and sort by total number of ones in their triangles. Greedily retain each new independent tape. This is a minimum weight basis: at every threshold the greedily selected tapes span every tape at or below that threshold, so no other basis can have more tapes with weights at most that threshold. Replacing just the three improved small-width bounds adds exactly (3^{\log_2 P-3}+19·3^{\log_2 P-4}+28·3^{\log_2 P-5}) for P≥32: gains one at width 4, nineteen at width 8, and twenty-eight at width 16. At P=8192 the improvement is 616,734 before endpoint accounting.

## No endpoint parity debit on this restricted bank

At row e, write n=s−e=Ph+r. The corrected Newton row can differ from the physical row only at x=n, in the collar coordinate x=i−(d−s). We charge only complete high rows q=0,…,h−1, as in the two-selector proof. Any top ribbon site in these rows has x≤hP−1<n. More strongly its triangle sites at age e+t have rightmost x≤hP−1−t<n−t, because every triangle shrinks by t and lies within that same low block. Thus **none of the charged cells is the corrected endpoint** of its row. No subtraction proportional to the parity of the final height is necessary for this bank. This only excludes the final ragged block of each ribbon; the separate [three-trailing-block selector](https://github.com/eliottcassidy2000/math/blob/8bc3b37fc651fb44be3318af34a5bb4684c878a3/research/gilbreath-all-four-pascal-selectors-three-trailing-blocks-and-loss-budget.md) excludes additional rear blocks.

The resulting parity-independent floors at widths 1024,2048,4096,8192 are respectively 3,896,752; 15,884,557; 64,430,884; and 260,401,513. No extrapolation across widths or from parity to integer height is assumed.

## Replays

Compile the following C code using `cc -O3 -o collar collar.c -lm`. Run `./collar 2048`, `./collar 4096` or `./collar 8192`. The last size needs roughly 330 MB at the sieve stage. Prime addresses in the sieve use 64-bit arithmetic. The newest-pivot elimination is the same filtered-basis method as in the original two-bank proof, here working in 64-bit chunks.

```c
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static int bit(uint64_t *s,uint64_t x){return (s[x>>7]>>(x>>1&63))&1;}
int main(int ac,char **av){
 const int P=ac>=2?atoi(av[1]):4096,R=P+64,N=(2*R+4)*P, W=(R+63)/64;
 const uint64_t X=(uint64_t)ceil((N+2.0)*(log(N+2.0)+log(log(N+2.0))+2));
 uint64_t *s=calloc((X>>7)+1,sizeof(*s));unsigned char *b=malloc(N);
 if(!s||!b)return 5;
 for(uint64_t j=3;j*j<=X;j+=2)if(!bit(s,j))for(uint64_t k=j*j;k<=X;k+=2*j)s[k>>7]|=1ULL<<(k>>1&63);
 uint64_t last=3;int k=0;for(uint64_t p=5;p<=X&&k<N;p+=2)if(!bit(s,p)){b[k++]=((p-last)>>1)&1;last=p;}
 if(k!=N)return 1;free(s);
 printf("P=%d R=%d N=%d last=%llu\n",P,R,N,(unsigned long long)last);fflush(stdout);
 for(int m=0;m<=1;m++){
  uint64_t *A=calloc((size_t)R*W,sizeof(*A)),*v=calloc(W,sizeof(*v));int *t=malloc(R*sizeof(*t));
  for(int i=0;i<R;i++)t[i]=-1;
  int maxd=0,maxp=0,mr=0;
  for(int j=0;j<3*P-1;j++){
   memset(v,0,W*sizeof(*v));
   for(int i=0,ofs=j;i<R;i++,ofs+=2*P)if(b[ofs]^(m?b[ofs+P]:0))v[i>>6]|=1ULL<<(i&63);
   int tm=j,w=0;
   while(w<W){
    if(!v[w]){w++;continue;}int p=w*64+__builtin_ctzll(v[w]);uint64_t *row=A+(size_t)p*W;
    if(t[p]<0){memcpy(row,v,W*sizeof(*v));t[p]=tm;break;}
    if(t[p]<tm){
     for(int l=w;l<W;l++){uint64_t z=row[l];row[l]=v[l];v[l]^=z;}
     int old=t[p];t[p]=tm;tm=old;
    }else for(int l=w;l<W;l++)v[l]^=row[l];
   }
   if(j<P-1)continue;
   int phase=j-P+1,rank=0,i=0;
   for(;i<R;i++)if(t[i]>=phase&&++rank==P)break;
   if(i==R){fprintf(stderr,"bad phase %d bank %d rank %d\n",phase,m,rank);return 4;}
   int d=2*P*i+j+m*P+1;if(d>maxd){maxd=d;maxp=phase;mr=i+1;}
  }
  printf("bank=%d cutoff=%d phase=%d rows=%d\n",m,maxd,maxp,mr);fflush(stdout);
  free(A);free(v);free(t);
 }
 free(b);return 0;
}

```

The independent enumeration and summation of exact small tile costs:
```js
const B=w=>w<12?w*w:Math.max(w*w,2*w*w-13*w/2+3);
const exact={};
for(const w of [1,2,4,8,16]){
 const cost=x=>{
  let s=0;
  for(let m=(1<<w)-1;m;m>>=1,x^=x>>1){
   for(let y=x&m;y;y&=y-1)s++;
  }
  return s;
 };
 const all=Array.from({length:(1<<w)-1},(_,i)=>[cost(i+1),i+1]).sort((a,b)=>a[0]-b[0]);
 const p=new Int32Array(w);let k=0,s=0;
 for(const [v,t] of all){let z=t;for(let i=w-1;i>=0&&z;i--)if((z>>i)&1){
  if(p[i])z^=p[i];else{p[i]=z;k++;s+=v;break;}
 }if(k===w)break;}
 exact[w]=s;
}
if(JSON.stringify(Object.values(exact))!=="[1,4,17,83,439]")throw Error("bases");
for(const [P,target] of [[1024,3896752],[2048,15884557],[4096,64430884],[8192,260401513]]){
 let s=B(P);
 for(let w=P/2,m=1;w>=1;w/=2,m*=3)s+=m*(exact[w]??B(w));
 if(s!==target)throw Error("mass "+P);
}
```

The remaining arithmetic obstacle is a genuine **upper** bound on the permissible mixed-parity collar in the marked larger-parent route; more exact lower floors alone cannot settle it.
