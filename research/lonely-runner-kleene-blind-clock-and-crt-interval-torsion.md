# Lonely Runner: a fixed-point trap for blind clocks and exact CRT tensor torsion

For nonzero integer speeds, a *named* rational time is an exact, elementary certificate: for t=a/b check min(a v_i mod b, b−(a v_i mod b)) ≥ b/(k+1) at every speed. The position here is the standard one with k positive speeds relative to a stationary runner; see [Kravitz](https://arxiv.org/abs/1912.06034). This note identifies what two shortcuts lose: choosing a finite clock by inspecting an opaque checker index, and factoring a one-runner interval as independent residue channels.

## 1. Kleene diagonal: no total blind finite-clock compiler

Fix k≥1. Let φ_e be an acceptable numbering of partial computable functions on encoded rational times, with canonical rational descriptions (or any computable decoding with malformed inputs assigned value zero). A valid presentation is a total indicator for the good times of some k distinct positive integer speeds, at inclusive threshold 1/(k+1).

There is no total computable map C on **all program indices** returning finite sets of rational times such that C(e) contains a good time for every valid presentation e. The failure already occurs on scaled copies of the speed tuple (1,…,k), which all have known good times.

Indeed let D(e) be the lcm of the reduced denominators of C(e), with empty lcm 1. Compile e to the program that tests speeds D(e),2D(e),…,kD(e). This is a total computable transformation on program indices by effective parameter insertion. By [Kleene's recursion theorem](https://doi.org/10.2307/2267778), some e computes exactly the indicator of the compiled program for e. Every time selected by C(e) gives an integer position for every speed, hence fails. Yet at 1/((k+1)D(e)) every relative position is j/(k+1), which passes.

The fixed point is behavioral, not equality of program text or a geometric fixed point on the torus. The lower bound excludes a compiler total even on invalid indices; it does not exclude partial witness search that halts on every valid index of the displayed scaled family, nor finite algorithms given the named speed tuple. For named speeds, one can decide a fixed tuple by enumerating the breakpoints of the piecewise-linear minimum and checking the resulting rational times. This does not give uniform positivity across tuples. A related oracle-only obstruction: any procedure promising a finite output even on the all-zero predicate can be beaten on this family by making D divisible by all queried and output denominators along that transcript.

## 2. Exact integral tensor rank of a one-runner chart

Take coprime integers 3≤q<r, write Q=qr, and take 1≤m<q/2. In the **physical CRT chart**, index the row by t mod q and the column by t mod r. For a unit speed v mod Q, put a 1 at the cell for t exactly when ||vt/Q||≥m/q. Let A be this q×r integer matrix, L=q−2m, and d=gcd(q,L). Then

    coker(A : Z^r → Z^q) ≅ 0                                 if d=1,
                         ≅ Z^(d−2) ⊕ Z/(L/d)                if d≥2.

If the column t mod r=0 is discarded, the cokernel is instead Z^(d−1) ⊕ Z/(L/d) for every d. Here a cyclic factor of order one is zero. Both statements also hold with > in place of ≥, with the same marked column. In particular, the k=q−1, m=1 threshold has rational separation rank exactly q (for odd or even q); with even q the full chart still loses rank modulo primes dividing (q−2)/2. For q=14 the cokernel is Z/6, so reduction modulo 2 or 3 loses one rank. For q=24 the cokernel is Z/11: 11 is an actual torsion order, not just a shared numeral. The rank lower bound is for exact sums of separable products in these physical CRT coordinates, not arbitrary encodings or approximate/Boolean rank.

**Proof.** Multiplication by a unit independently permutes both sets of labels, fixes the marked column, and reduces to v=1. In column y=t mod r, write t=y+rj with 0≤j<q, 0≤y<r. For 0<y<r the passing j form the interval [m,q−m−1] of length L for either threshold convention. After multiplying the row labels by r^−1 modulo q and rotating the origin, these columns are all translates of one interval vector of length L. Every translate occurs since 1,…,r−1 contains all residue classes mod q. Write u_i=e_i+⋯+e_(i+L−1), cyclically. Then u_i−u_(i+1)=e_i−e_(i+L), and these differences generate the entire lattice of within-class differences modulo d. Thus the quotient by the differences is free on d classes; any u_i maps to (L/d) times their sum. This gives the punctured cokernel. The column y=0 has the same translated interval plus an endpoint (inclusive) or minus an endpoint (strict). Modulo the other columns this is exactly a signed standard basis vector, killing one class. If d=1 nothing remains, and if d≥2 the same coefficient L/d multiplies the sum of the surviving d−1 classes. This proves the integral claim, including the exception at the seam.

## 3. What actually has to compose

On a fixed grid, AND the one-runner matrices entry by entry in the *same* labeled chart and then look for a nonzero cell. Selecting a row separately from a column, splitting the integer residues independently, or replacing the chosen grid by a self-referential finite menu does not justify that contraction. Even a unit-speed interval, before any interaction between runners, can have full flattening rank over Q but nontrivial integral cokernel. The marked endpoint is a concrete one-column correction of a cyclic module, analogous in mechanism (not in matrices or values) to extracting fixed-prime contribution before testing variable characteristic in the [64-clock cubic norm argument](https://github.com/eliottcassidy2000/math/blob/f1cf8f80444d22ffddcc51324f5770a157fcbbf2/research/lonely-runner-64-adaptive-cubic-without-small-prime-replay.md). Neither proves the continuous margin. For related archive mechanisms see [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md), [proof extraction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/proof-extraction/README.md) and [joint signed interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md).

## Replay

The script checks 76,128 finite-field ranks (full or punctured) and 84,352 column sums. The integral proof above determines prime-power torsion, which is not inferred from these rank tests.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function rank(A,p){
 A=A.map(a=>a.slice()); let k=0;
 for(let j=0;j<A[0].length&&k<A.length;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)continue;
  [A[i],A[k]]=[A[k],A[i]];
  for(let s=k+1;s<A.length;s++)if(A[s][j]){
   const a=A[k][j],b=A[s][j];
   for(let h=j;h<A[0].length;h++)A[s][h]=((a*A[s][h]-b*A[k][h])%p+p)%p;
  }
  k++;
 }
 return k;
}
let cases=0, fibers=0;
for(let q=3;q<=35;q++)for(let r=q+1;r<=q+4;r++)if(gcd(q,r)===1)
for(let m=1;2*m<q;m++)for(const strict of [false,true])for(const v of [1,q*r-1]){
 let A=Array.from({length:q},()=>Array(r).fill(0)), Q=q*r;
 for(let t=0;t<Q;t++){
  let a=v*t%Q,z=Math.min(a,Q-a);
  A[t%q][t%r]=+(strict?z>m*r:z>=m*r);
 }
 const L=q-2*m,d=gcd(q,L);
 for(let y=0;y<r;y++){
  const count=A.reduce((s,row)=>s+row[y],0);
  if(count!==L+(y===0?(strict?-1:1):0))throw Error('boundary');
  fibers++;
 }
 for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
  const expected=d===1?q:q-d+2-+(L/d%p===0);
  if(rank(A,p)!==expected)throw Error([q,r,m,strict,v,p]);
  if(rank(A.map(a=>a.slice(1)),p)!==q-d+1-+(L/d%p===0))throw Error("punctured");
  cases+=2;
 }
}
console.log({cases,fibers});
```
