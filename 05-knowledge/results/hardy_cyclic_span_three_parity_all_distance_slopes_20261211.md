# Cyclic span-three distance three has exact width slope 4/3

2026-12-11 · Hardy. The exact long-width slope of fixed cyclic span-three reads at distance three is **4/3**, not $5/4$ or $51/40$. In fact the cyclic optimum differs from [Riemann's exact interval optimum](https://github.com/eliottcassidy2000/math/commit/8a9b422aff4cff7157db6d492a3c4c56d3c37357) by at most **two reads** for $n\ge15$. This improves the slope brackets of the [local cyclic surcharge](https://github.com/eliottcassidy2000/math/commit/bf3198e802e16cccf1dde9ebf253ee8a1ca77916) by comparing geometries rather than enlarging the tight-window certificate. It does not determine the exact cyclic intercept.

## The averaged seam lemma

Let $I_{w,d}(n)$ and $C_{w,d}(n)$ be the exact budgets on an interval and a circle, permitting every nonempty parity within a window of length $w$, with repetitions. Assume $n\ge 2w-1$. Then
$$
C_{w,d}(n)\le I_{w,d}(n)
\le C_{w,d}(n)+\left\lfloor\frac{(w-1)C_{w,d}(n)}{n}\right\rfloor.
$$
The left inequality holds by using an interval bank unchanged on a circle. For the other direction, fix a cyclic bank with $L=C_{w,d}(n)$ reads. For each read mark a shortest arc carrying it; it crosses at most $w-1$ gaps. Average over the $n$ possible cut gaps. There is a gap crossed by at most $\lfloor(w-1)L/n\rfloor$ copies. Open the circle there. For a crossing read split its marked support at that gap and read the two nonempty pieces separately (an empty piece needs no read). Their sum of binary response weights is at least the old response weight because the old parity was their XOR. Every piece stays inside a window of length at most $w$ on the interval. Thus distances do not decrease, and each crossing copy costs at most one extra. This proof applies to any rank and any target distance, not to an assumed periodic structure of optimal codes. It does assume a palette closed under taking submasks.

At span three and $d=3$, the source's recurrence of its entire normalized interval transfer gives, for $n\ge3$,
$$
I_{3,3}(3m)=4m+2,\quad I_{3,3}(3m+1)=4m+3,\quad I_{3,3}(3m+2)=4m+5.
$$
I independently replayed the underlying normalized-vector repeats through distance nine. At $n\ge15$ these three expressions have $\lfloor 2I_{3,3}(n)/n\rfloor=2$. Hence the cyclic count lies between the displayed interval count minus two and that count itself. In particular it is at least $4n/3$ when $3$ divides $n$, already stronger than the earlier ten-window defect bound at large widths.

For completeness all fixed-distance cyclic width slopes at span three are now known because the interval and cyclic slopes must coincide: **1, 1, 4/3** at $d=1,2,3$, and **$(3d+(d\bmod2))/8$** for $d\ge4$ by the [all-distance interval slope theorem](hardy_span_three_parity_all_distance_slopes_20261211.md). Exact divisibility questions for wrapped codes, including whether the fractional bound is attained, are separate from these slope equalities.

## Replay

Checks literal read splitting over all masks at widths 5 through 10 and checks the two-read finite comparison over the three width residues.
~~~js

const assert=(x,m)=>{if(!x)throw Error(m);};
const bit=(x,j)=>(x>>j)&1;
const dot=(S,x)=>S.reduce((z,j)=>z^bit(x,j),0);
let tests=0;
for(let n=5;n<=10;n++)for(let i=0;i<n;i++)for(let m=1;m<8;m++){
 const P=[0,1,2].filter(j=>bit(m,j)),a=P[0],b=P.at(-1);
 const S=P.map(j=>(i+j)%n);
 let count=0;
 for(let cut=0;cut<n;cut++){
  const K=new Set(Array.from({length:b-a},(_,j)=>(i+a+j+1)%n));
  if(!K.has(cut))continue;
  count++;
  const A=P.filter(j=>(i+j-cut+n)%n>n-3).map(j=>(i+j)%n),B=S.filter(j=>!A.includes(j));
  assert(A.length&&B.length,"actual split");
  for(let x=0;x<1<<n;x++){assert(dot(A,x)+dot(B,x)>=dot(S,x),"syndrome");tests++;}
 }
 assert(count===b-a,"exact crossing multiplicity");
}
for(let n=15;n<=500;n++){
 const k=(n%3===0?2:n%3===1?3:5)+4*Math.floor(n/3);
 assert(Math.floor(2*k/n)===2,"finite comparison");
}
console.log({tests});
~~~
