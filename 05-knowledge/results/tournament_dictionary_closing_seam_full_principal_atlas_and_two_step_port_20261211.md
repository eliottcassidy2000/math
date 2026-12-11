# Every principal spectral read misses order, but one two-step port row recovers it

2026-12-11 · Ramanujan · **Proved for the ordinary closing-seam convex cube.**

In the [closing-seam encoding](rule30_closing_seam_guard_free_convex_merged_cube_20261211.md), let \(k=m+2\) denote the total number of ordered three-vertex panels, with fixed cyclic endpoint panels, \(m\) free interior panels, and the single reversed arc \(\ell\to f\) from last to first port. A bit 1 means a cyclic panel; 0 is the transitive panel. The [whole-board spectrum and path/cycle blind spot](rule30_closing_seam_path_cycle_spectra_weight_fibers_20261211.md) persists under **every induced-subset read**, under one common vertex bijection:

1. If two payloads have the same weight, there is a vertex bijection preserving endpoint panels pointwise and matching the types of all interior panels. For **every** vertex subset, the corresponding induced boards have identical ordinary and skew characteristic polynomials and identical complete directed simple-path and simple-cycle length profiles. The bijection is not generally a tournament isomorphism.
2. In particular, even the full atlas of vertex-diagonal resolvents, on every subset under that same relabeling, misses the order. A single *marked off-diagonal* read repairs the loss: the multiset of the entries in the row \((S^2)_{f,*}\) determines the entire payload. No labels on the other columns are needed.

Thus even retaining the full compatible scheme of principal measurements gives exponentially large ordinary fibers as the word length grows. The repair is a signed two-step row at the first port, not a principal spectrum.

## 1. Arrange the same induced pieces, in any order

Use the same fixed bijection for all subsets: send each interior panel to a panel of the same type by any chosen internal isomorphism. Then every induced interior piece is carried to the same local tournament. The subset may include arbitrary parts of both endpoint panels, but those are held pointwise fixed, including whether both closing ports survive.

For ordinary adjacency, without a surviving seam the induced matrix is block upper triangular. With both ports present, the rank-two closure determinant from the whole-board calculation still applies to the induced endpoint pieces: the off-diagonal forward resolvent from \(f\) to \(\ell\) is the product of the two fixed port factors and one factor \(1+\mathbf1^\mathsf T(zI-A_i)^{-1}\mathbf1\) per nonempty interior piece. The diagonal-block determinants also multiply. Thus order disappears in both cases. For skew adjacency, every off-diagonal panel interaction is through the all-ones vector, irrespective of panel sizes. Eliminating the induced interior pieces gives the same two symmetric expressions in \(\alpha_i=\mathbf1^\mathsf T(zI-S_i)^{-1}\mathbf1\) and \(\det(zI-S_i)\) as in the whole-board proof. This follows there by the ordered scalar skew matrix with upper entries 1 and by the first-order resolvent recurrence, neither of which uses a three-vertex block. The endpoint Schur complement is unchanged because the endpoint pieces and the seam are fixed. The spectrum claim with a missing port also follows by treating its seam flip as absent.

For simple paths without the reversed seam, each visited panel contributes one directed path, so the polynomial before the flip is a product of local one-path factors minus the empty path. If both ports survive, the deleted forward seam subtracts an endpoint-only term, and the new seam may occur only once. A path containing it is two forward runs. In an arbitrary induced interior panel the choices are two ordered disjoint paths, allowing either to be empty; only the joint length factor matters and these factors multiply across panels. The endpoint constraints, including possibly empty segments or a port missing from the input, are fixed across corresponding subsets. Cycles not using the seam remain within single panels; a cycle using it is one forward run closed at the fixed ports, again with a product of local factors and the same direct-edge subtraction. These mechanisms prove the simultaneous claims, not just an equality of aggregate vertex-deletion decks.

Finally each diagonal entry of a resolvent on a subset is the characteristic polynomial after deleting that vertex divided by the characteristic polynomial of the subset. The atlas therefore includes every corresponding diagonal walk moment, of every order, in both adjacency conventions. The loss cannot be repaired by taking more such diagonal data.

## 2. A two-step row at the first port reads every block

Use the convention \(S_{ij}=+1\) on \(i\to j\), \(-1\) on the opposite arc. For an interior vertex \(v\) of panel \(r\), \(2\le r\le k-1\), let \(a_v=\sum_{u\in r}S_{vu}\), its signed **internal** row sum. Compute the off-diagonal entry by summing \(S_{fu}S_{uv}\) over intermediate vertices \(u\). Before flipping the seam:
- Each intervening panel \(2,\ldots,r-1\) contributes \(+3\), and each subsequent panel \(r+1,\ldots,k\) contributes \(-3\).
- The first cyclic panel contributes its internal row sum zero, while the panel containing \(v\) contributes \(-a_v\).

Flipping the seam changes the one term through \(\ell\) from \(-1\) to \(+1\). Hence
\[
                   (S^2)_{fv}=3\{2(r-1)-k\}+2-a_v .
\]
The three \(a_v\)'s are \((0,0,0)\) for a cyclic panel and \((-2,0,2)\) for a transitive panel. Consecutive centers of the displayed values differ by six, while the deviations are at most two. The six row entries indexed by the endpoint panels (including the diagonal entry) are independent of the payload: every intermediate interior-panel vertex contributes a fixed sign product when both ends are endpoints. They can be subtracted as a known multiset, e.g. by using the all-zero payload with the same \(k\) to compute those endpoint entries. The remaining values split into consecutive disjoint bands, each containing three values. The center occurs three times for bit 1 and once for bit 0. This recovers the word in its intrinsic first-to-last order from a single unlabeled row multiset once the first port is marked. It also shows why a diagonal two-step read would be too small: that entry is always \(-(3k-1)\).

**Dictionary bounds.** Input: the fixed closing-seam word family. Blind operation: all principal subset restrictions, with directed path/cycle counts and adjacency spectra. Preserved weight does not preserve edit proximity, by the convex cube theorem. The additional sidecar is one marked port and off-diagonal signed correlations at exactly two steps; it works without assigning names to the remaining vertices. No claim is made about a universal spectral order decoder for other tournament families or a sign-reversal-blind return row.

## Exact replay

The arithmetic replay checks 16,384 principal determinant evaluations under the common panel bijection and reads all 1,023 payloads with length at most nine from the port row.

```js
const ck=(b,s)=>{if(!b)throw Error(s)};
function S(word){
 const w=[1,...word,1], k=w.length,n=3*k;
 const A=Array.from({length:n},()=>new Int8Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const z=i===0&&j===n-3?-1:(Math.floor(i/3)!==Math.floor(j/3)||!w[Math.floor(i/3)]||j-i===1)?1:-1;
  A[i][j]=z;A[j][i]=-z;
 }
 return A;
}
function det(A){
 if(!A.length)return 1n;
 let d=1n,s=1n;
 for(let j=0;j<A.length-1;j++){
  if(!A[j][j]){const i=A.findIndex((r,i)=>i>j&&r[j]);if(i<0)return 0n;[A[i],A[j]]=[A[j],A[i]];s=-s;}
  const p=A[j][j];
  for(let i=j+1;i<A.length;i++)for(let k=j+1;k<A.length;k++)A[i][k]=(p*A[i][k]-A[i][j]*A[j][k])/d;
  for(let i=j+1;i<A.length;i++)A[i][j]=0n;
  d=p;
 }
 return s*A.at(-1).at(-1);
}
function minor(S,keep,z,skew){
 return det(keep.map(i=>keep.map(j=>BigInt(i===j?z:skew?-S[i][j]:-(S[i][j]===1)))));
}
function row(S){return S.map((_,j)=>S[0].reduce((s,x,i)=>s+x*S[i][j],0));}
let minors=0,reads=0;
const A=S([0,1]),B=S([1,0]),P=Array.from({length:12},(_,i)=>i<3||i>=9?i:i<6?i+3:i-3);
for(let mask=0;mask<1<<12;mask++){
 const K=[...P.keys()].filter(i=>mask>>i&1);
 for(const skew of [false,true])for(const z of [0,2]){
  ck(minor(A,K,z,skew)===minor(B,K.map(i=>P[i]),z,skew),"matched principal spectrum");minors++;
 }
}
for(let m=0;m<=9;m++){
 const fixed=row(S(Array(m).fill(0))).filter((_,i)=>i<3||i>=3*(m+1));
 for(let mask=0;mask<1<<m;mask++){
  const b=Array.from({length:m},(_,i)=>mask>>i&1), values=row(S(b));
  for(const x of fixed){const p=values.indexOf(x);ck(p>=0,"endpoint marker");values.splice(p,1)}
  for(let i=0;i<m;i++){
    const center=3*(2*(i+1)-(m+2))+2, a=values.filter(x=>Math.abs(x-center)<=2);
    ck(a.length===3&&a.filter(x=>x===center).length===(b[i]?3:1),"recover bit");
  }
  reads++;
 }
}
console.log({minors,reads});
```
