# 1024 additive-seam rows: 65014–65024 and a forced high-direction subspace

The unrestricted minimum at 1024 rows is between **65,014 and 65,024**. A candidate in that interval without an optimal 512-half has exactly 63 or 127 high directions, and they form a linear subspace after adjoining zero. Each high direction has 358–368 bad pairs. Every other direction has at most 48.

The input is the [exact 512-row minimum and post-optimum floor 16164](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_exact_512_recursive_fiber_caps_20261213.md). The three-bit pullback supplies 65,024 at 1024 rows. A candidate at or below 65,024 with an optimal 512-half is already forced to have at least 65,024 by the cross-cost bound. Otherwise every half has H=16,164 failures or more.

## Sharper crossing bound

Reuse the good-fiber graph, bad-fiber graph, and recursive outside deficit from the [256 proof](https://github.com/eliottcassidy2000/math/blob/e19235645bf7e44db1c27ca9c667aaba64ffb059/research/additive_seam_exact_256_recursive_fiber_caps_20261213.md). At r=10 the caps are (c₅,…,c₁₀)=(32,32,8,8,2,0). The general cap derivation in the 512 note applies. A good row clique has size at most 21: 22 rows would give 21 anchors with off-diagonal-one Gram whose only possible dependence is their sum, but Q(sum)=21+binom(21,2)=1, excluding it. Thus good-fiber clique number is at most 10 and the clean bad-fiber graph uses D_21.

Take a maximum w-clique and k exterior vertices with neighbor counts d_i in that clique. Counting with multiplicity, not just by which vertices qualify, gives
    sum_i binom(d_i,j) ≤ B_j = binom(w,j)(c_j−(w−j)).
The integer function d↦binom(d,j) is discretely convex. For a prescribed total neighbor count, its sum is minimized by degrees differing by at most one, by pairwise smoothing. Let d be maximal with k·binom(d,j)≤B_j; if d=w there is no crossing improvement from this cap. Otherwise at most
    kd + floor[(B_j−k·binom(d,j))/(binom(d+1,j)−binom(d,j))]
neighbors are possible in total. Subtract from wk, maximize the deficit over j and the trivial deficit k, and feed this into the recursive exterior bound. The exact short check below excludes *every* direction count between 49 and 357 inclusive when total M≤65,024.

The half-averaging ceiling gives m_d≤M−4H=M−64,656≤368. An occupied high direction must exist: otherwise M≤48·1023, contrary to the direct average over halves, (q/2−1)M≥2(q−1)H. Hence some m_d≥358 and M≥64,656+358=65,014.

## The surviving high counts cannot occur independently

In the [unrepaired linear direction code](additive_seam_exact_128_sum_free_empty_directions.md), its word for d has weight W_d=(q/8)(M−4H−m_d). By the Hamming triangle inequality, for distinct high directions d,e,
    m_(d+e) ≥ m_d + m_e − (M−4H) ≥ 716−368=348.
The excluded interval 49–357 forces d+e high. Adjoining zero therefore gives a linear subspace. With b high directions the total satisfies
    M≤368b+48(1023−b),    M≥358b.
Together with 65014≤M≤65024, this bounds b between 50 and 181. Its only allowed values of the form 2^d−1 are 63 and 127. Thus a surviving candidate must organize its large bad-pair direction counts into a rank-six or rank-seven subspace. This does not yet eliminate those cases.

## Integer replay

```js
const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   const X=Math.max(k,...Array.from({length:w-base},(_,j)=>{const a=base+1+j;let B=C(w,a)*(cap[a]-(w-a)),d=0;while(d<w && k*C(d+1,a)<=B)d++;if(d===w)return 0;return (w-d)*k-Math.floor((B-k*C(d,a))/(C(d+1,a)-C(d,a)));}));
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+D(m,bad)),cap};
}

const {f}=model(10);
const minGap=Math.min(...Array.from({length:357-49+1},(_,i)=>f(i+49)));
if(minGap<=65024)throw Error(minGap);
console.log({minGap,ceilingOffset:4*16164,maxM:65024-4*16164});

```
