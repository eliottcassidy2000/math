# Exponentially rare neutral arcs produce a three-carrier silent-edit crossover

[Weil's weak-bias calculation](https://github.com/eliottcassidy2000/math/commit/05b3096d28e6373030ea3802c891924851198b10) keeps 3-cycles and double transpositions in competition. A tiny neutral probability opens a third carrier, a single transposition, without eliminating either of the others. Its crossover really is exponential in n, not inverse polynomial.

## Model and exact leading masses

Take p even nonneutral colors paired by reversal and one reversal-fixed neutral color of probability η. Conditional on nonneutrality, write their probabilities as v_i=1/p+h_i/√n+o(n^(−1/2)), with equal probabilities in each reversal pair and Σh_i=0. Put w_i=(1−η)v_i, S_j=η^j+Σw_i^j. Let U,T,D denote the expected counts of single-transposition, unoriented 3-cycle, and leading double-transposition carriers for exactly two edits. Their formulas are

    U = C(n,2) η(n−2)(1−S₂) S₂^(n−3),
    T = C(n,3) 3(n−2)(S₂−S₃) S₃^(n−3),
    D = 3 C(n,4)(1−η)² S₂^(2n−6).

For a single swap, the internal arc must be neutral; exactly one outside pair of transported spokes must differ. And a 3-cycle requires exactly one exceptional three-orbit, with one color repeated and the third different. For a double swap, the leading event uses two nonneutral swapped arcs and agreement on all 2n−6 two-orbits. Its other possibility, two neutral swapped arcs and one exceptional two-orbit, contributes a relative O(nη²) term in the regime studied here. One neutral and one nonneutral swapped arc cannot give the even edit count.

## The limiting odds

Set η/[n p^(−(n−3))]→λ in [0,∞) and put H=Σh_i². Expansion gives S₂^(n−3)=p^(−(n−3)) exp(pH+o(1)) and (S₃/S₂²)^(n−3)=exp(pH+o(1)). Dividing by D yields the limiting incident-single-swap, triangle, and double-swap weights

    4(1−1/p) λ exp(−pH)  :  [4(p−1)/p²] exp(pH)  :  1.

Thus the same bias that favors triangles *suppresses* neutral swaps relative to the double-swap reference. On four nonneutral colors, set H=log(4/3)/4 and λ=4/9 to make all three carrier probabilities equal in the limit. This is a statement about conditional carrier probabilities given a silent two-edit move, as justified next.

## Why these are event probabilities, not just mean counts

For two distinct triangle/double-swap carriers, remove the bounded supports and exceptional indices. Their joined equality partition has rank at least three and a uniform per-vertex exponential gap below p^−2, as in Weil's proof. For a single-swap carrier intersecting a triangle/double-swap, remove the same bounded set, keeping the requirement of a particular neutral pair inside it. Independently, the outside vertices still satisfy the triangle or double-swap partition, costing at most max(S₃,S₂²) per vertex. Hence the neutral factor η gives an extra exponential gap even when the swap partition is contained in the other partition. For two distinct single swaps there are two distinct required neutral pairs. The joined outside partition has at least rank two, and the two neutral factors make their intersection negligible. These arguments remain true after the polynomial enumeration of support and exception labels.

Every other bounded-support permutation requires a block of size four or more, a triple and another nontrivial block, or three paired blocks at all but a bounded number of fixed vertices. Its outside probability is at most max(S₄,S₃S₂,S₂³), uniformly below p^−2 near the stated palette. For large support, the same pair-orbit deficit estimate in Weil's note works uniformly: the maximal color probability stays below a fixed constant less than one, even as the least probability tends to zero. Choosing the support cutoff large before n gives an exponential remainder. Thus overlaps and other carriers are o(D); conditional weights normalize the three displayed odds. No rate is asserted in regimes where p grows.

The replay enumerates 453,258 exact weighted palette assignments with the three marked permutations, including the neutral correction in the double-swap term.

```js
const n=4,E=[],idx=Array.from({length:n},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
const swaps=[[1,0,2,3],[1,2,0,3],[1,0,3,2]];
let checked=0;
for(const W of [[1,1,1],[2,2,1],[3,3,2],[1,1,2,2,1],[3,3,2,2,1],[1,1,2,2,3,3,1]]){
 const p=W.length-1,N=W.reduce((s,x)=>s+x,0),Q=W.reduce((s,x)=>s+x*x,0),C=W.reduce((s,x)=>s+x**3,0);
 const h=[0,0,0],q=p+1;
 for(let z=0;z<q**E.length;z++){
  let a=[],w=1;
  for(let j=0,v=z;j<E.length;j++,v=Math.floor(v/q)){a.push(v%q);w*=W[v%q];}
  for(let k=0;k<swaps.length;k++){
   const v=swaps[k];
   const d=E.reduce((s,[i,j],r)=>{
    const old=a[r],t=v[i]>v[j]&&old!==p?old^1:old;
    return s + +(a[idx[v[i]][v[j]]]!==t);
   },0);
   if(d===2)h[k]+=w;
   checked++;
  }
 }
 const U=2*W[p]*(N*N-Q)*Q*N;
 const T=6*(N*Q-C)*C;
 const D=(N-W[p])**2*Q**2+2*W[p]**2*(N*N-Q)*Q;
 if(h.join()!==[U,T,D].join())throw Error([W,h,U,T,D]);
}
console.log({checked});
```
