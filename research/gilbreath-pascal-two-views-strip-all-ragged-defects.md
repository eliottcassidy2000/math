# Two marked views recover the complete corridor rank

Euler's [three-view gluing](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/gilbreath-three-views-exact-shared-rank-defect.md) proves that the two complete half-block banks together have full rank. The two-view test below proves **full rank in each shifted physical bank**, and works after discarding several whole blocks. It uses Pascal coordinate extraction to kill the missing degrees, rather than finding and matching their kernel vectors.

## A Pascal selector for a trailing Newton defect

Let P and L be dyadic. Use a terminal age e, a width w≤P−e, and a residue interval [u,u+w) in [0,P). At fixed residue u+i, the corrected terminal parity as a function of high block index q is a Newton polynomial of degree at most h=floor((s−e)/P), by Lucas. Retain the same complete physical observations q=0,…,h−m at every residue, where 1≤m≤h+1; if m=h+1 there are none. This discards the final ragged block and, for m>1, some preceding complete blocks.

If a vector annihilates all retained rows, the corresponding combination f(q) lies in the span of binom(q,k) for h−m<k≤h, by triangular Newton interpolation. For an integer c in [0,L) define
```
V_c f(t) = XOR_(a submask of c) f(Lt+a).
```
On a basis element with k=Lb+d this is exactly delta_(c,d) binom(t,b). Lucas gives the common upper factor and the lower count is 2^(popcount(c)−popcount(d)) if d is contained in c, otherwise zero. The formula holds at signed t as well. In particular a selector with c outside the m consecutive forbidden residues kills f.

The anchored V_c bank is an actual finite-difference read at age cP: its raw top rows are the XOR of the P-blocks at offsets aP, and the age-e, width-w read is just the first w forward differences of order e in each such raw row. If the raw bank spans full width P in every alignment modulo LP, those age-e rows span full width w. Therefore the annihilating vector must be zero whenever its missing interval avoids one certified selector.

Two selectors always work when m≤L/2: take c=0 and c=L/2, opposite points on the radix cycle. More generally, for 1≤m<L, the minimum number of **Pascal selectors** covering every placement of the missing interval is ceil(L/(L−m)): the complement has length L−m and must hit the selector set, so its largest circular consecutive gap is at most L−m. Evenly spaced integer choices attain the bound. This is a sharp budget for these selectors, not a lower bound for arbitrary linear probes.

## Actual primes and every ribbon

For L=2 and m=1, c=0 is the pure alternate bank, and c=1 is the XOR of consecutive blocks on alternate starts. An even missing degree is killed by the second, an odd one by the first. *Both* are checked in every alignment modulo 2P; this permits the unknown origin c of the true collar and every shifted ribbon. Hence each ribbon in the [recursive rank tiling](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md) has **full** rank without any 11/101 motif assumption. In each triangle the rank forces w independent physical top tapes and hence at least B(w) odd cells. Since the triangles partition the P² row/residue slots, the bound is the following, with **no correction**. At its first age e, a physical ribbon uses only q<h=floor((s−e)/P), so its rightmost initial address is at most Ph−1. At its t-th age this is at most Ph−1−t, strictly below the corrected endpoint s−e−t. Therefore every charged cell is an actual odd cell regardless of apex parity. [Euler's two-block replay](https://github.com/eliottcassidy2000/math/blob/7b91db1d873c19e6c5bbdbe8ad2d8fda3ddb64ff/research/gilbreath-four-clock-two-trailing-blocks-exact-certificate.md) suggests a movable cut: for any a+b=m with a,b≥0, retain q=a,…,h−b instead. Translate q to q−a before interpolation. All masks use the new phase, which the same all-alignment certificate covers. When b≥1 all selected cells still avoid the corrected endpoint. This gives the rank bound on every such trimmed physical collar, not just on the earliest possible choice of complete blocks.
```
B(P) + sum_(j=0)^(log2 P−1) 3^j B(P/2^(j+1)).
```
Taking e=0 and w=P also gives floor(s/P)≥P, i.e. s≥P². All statements concern hypothetical late failures on the actual odd-prime half-gap wall. They do not prove Gilbreath.

Archive bridges: [guarded Ferrers digits](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) supply the finite cyclic occupancy viewpoint; [Newton universality](https://github.com/eliottcassidy2000/math/blob/2ff2e0c78e91a06309b7de5be811e97ea46714db/05-knowledge/results/continuing8_20260906_newton_universality_audit.md) distinguishes the missing coefficient from a new unknown local basis; [tetrahedral mixing](https://github.com/eliottcassidy2000/math/blob/bfcd47a19e9ba712bb37efe30e1ea91d3962f7a0/research/tetrahedral-all-lie-adaptive-lower-three-candidates.md) keeps pure and XOR queries in the same marked space. None is a prime-distribution assumption.

## Verified two-bank receipts

| P | Available paired rows | Pure cutoff | XOR cutoff | Last prime sieved |
|---:|---:|---:|---:|---:|
| 256 | 320 | 134911 | 135373 | 2232203 |
| 1024 | 1088 | 2126303 | 2121398 | 36487487 |
| 4096 | 4160 | 33670712 | 33675955 | 656122879 |

At width 4096, both certificates apply from depth 33,675,955. They force s≥16,777,216 and at least 64,225,306 actual odd cells, for either final-height parity. At width 1024 the corresponding cutoff is 2,126,303 and the mass is 3,873,910 for either parity. The replay uses lowest pivots and newest column timestamps. Upon restricting input rows to an initial interval, precisely the pivot vectors with pivot in that interval remain, and they stay independent; hence the last of the first P current-window pivots is the exact needed row count in that phase. The raw cutoff includes the last top input in the window and, for the mixed bank, the additional P shift.

```js
function run(P,R){
  const N=(2*R+4)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let mixed=0;mixed<=1;mixed++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<3*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=2*P*i+j;if(b[t]^(mixed?b[t+P]:0))u[i>>5]|=1<<(i&31);}
      let time=j,w=0;
      while(w<W){
        const bits=u[w];if(!bits){w++;continue;}
        const pivot=(w<<5)+31-Math.clz32(bits&-bits),line=pivot*W;
        if(stamp[pivot]<0){A.set(u,line);stamp[pivot]=time;break;}
        if(stamp[pivot]<time){
          for(let l=w;l<W;l++){const old=A[line+l];A[line+l]=u[l];u[l]^=old;}
          const old=stamp[pivot];stamp[pivot]=time;time=old;
        }else for(let l=w;l<W;l++)u[l]^=A[line+l];
      }
      if(j<P-1)continue;
      let rank=0,i=-1,phase=j-P+1;
      for(let k=0;k<R;k++)if(stamp[k]>=phase&&++rank===P){i=k;break;}
      if(i<0)throw [P,R,mixed,phase,rank];
      const d=2*P*i+j+mixed*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}
for (const P of [256,1024,4096]) console.log(run(P,P+64));
```
