# A single tournament arc flip always has an integral Hamilton-path witness

[Chan–Pak's realization problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is about realizing positive odd values of the unweighted directed Hamilton-path count. This note tests a different question: when one changes a registered seam arc in a candidate tournament, can a weighted version always see the change, even if the Chan–Pak count is unchanged? Yes. It joins the [prime-log minor criterion](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76) to an exact integral one-arc test. It does not assert that the Schanuel release has been independently verified; see [the pinned dependency audit](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d).

For each ordered pair of distinct labels use a separate variable X_uv. Write P_T for the sum over directed Hamilton paths in T of the product of the variables of their consecutive ordered arcs. Its coefficients are 0 or 1: the set of ordered arcs of a spanning path determines its entire traversal. It specializes at all variables 1 to the Chan–Pak count.

**One-flip witness.** Let T and T' differ only on the edge xy. Pick a directed Hamilton path w_1,...,w_m on the vertices outside x,y (existence by Rédei, or incremental insertion). If m=0 use the seam alone. Otherwise one of the two orders of the block x,y can be inserted into that path:
- If either of x,y beats w_1, put it last in the block and prepend.
- If w_m beats either of the pair, put the beaten vertex first in the block and append.
- Otherwise w_1 beats both and w_m beats neither. Take the first w_(i+1) not beating both, and take as the last block vertex whichever beats w_(i+1). The preceding w_i beats the first block vertex, so insertion works.

The completed path belongs to exactly one of the two tournaments. Every path not using the flipped pair cancels in P_T-P_T', and the witness monomial has coefficient +1 or -1. Thus the difference is nonzero with content one, hence nonzero as a polynomial modulo **every** prime. More concretely, set precisely the witness's ordered arc variables to 1 and all others to 0. The difference reads +1 or -1 over the integers and over any field; degree n-1 means no alternate monomial survives. This test works with marked labels and a known candidate flip. It is not an unmarked reconstruction theorem.

**One universal scalar, conditional.** Over the reals, instead give every ordered arc its own prime p_uv and set X_uv=log p_uv. By unique factorization the prime logarithms are rationally independent. The prime-log consequence of complex Schanuel makes them algebraically independent, so the single specialized path statistic separates all one-arc flips in that marked bank without choosing a different witness specialization per pair. This says nonzero, not numerically well separated. It also leaves the target P_T(1) unchanged and gives no new odd-number realizations merely by specialization.

**Finite Frobenius seam.** In the polynomial model modulo p, absolute Frobenius sends P(X) to P(X^p); this preserves nonvanishing of a witness and never merges different exponent vectors. The same witness survives Frobenius at the Boolean specialization since 0 and 1 are fixed. This is a finite coefficient-level compatibility, not shtuka descent. For example, the rank-one coefficient Frobenius sigma over F_(q²)[[z]] fixes z and raises constants to q. A unit a in a semilinear arm a sigma can be removed by a change of generator only if a sigma(a)=1, by iterating the gauge equation. Taking q=3, a=1+z has a sigma(a)=(1+z)^2 !=1; formal polynomial distinction, or a characteristic-zero logarithmic inequality, cannot annul that integral norm gate. A useful next step is to compare path supports *after* a specific proposed Frobenius-compatible gluing with the untwisted witness support, rather than assuming a generic coefficient specialization gives the gluing.

## Exact regression
All 5,325 unordered one-flip pairs on 2–5 marked vertices separate. The original scalar counts alias for 1,199 of those pairs. Directed path words and directed-arc monomials are equivalent here.
```js
const totals=[];
function perms(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(q=>[v,...q]));}
for(let n=2;n<=5;n++){
 const E=[], index=Array.from({length:n},()=>Array(n));
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){index[a][b]=index[b][a]=E.length;E.push([a,b]);}
 const P=perms(Array.from({length:n},(_,i)=>i)).map(p=>{
  let req=0,fwd=0;
  for(let i=0;i<n-1;i++){
   const bit=1<<index[p[i]][p[i+1]];
   req|=bit;if(p[i]<p[i+1])fwd|=bit;
  }return {req,fwd};
 });
 const runs=Array.from({length:1<<E.length},(_,m)=>P.map(({req,fwd})=>+( (m&req)===fwd )));
 let pairs=0,scalarAliases=0;
 for(let m=0;m<runs.length;m++)for(let e=0;e<E.length;e++){
  const bit=1<<e;if(m&bit)continue;const a=runs[m],b=runs[m|bit];
  if(!a.some((v,i)=>v!==b[i]&&(P[i].req&bit)))throw Error('blind flip');
  if(a.reduce((x,y)=>x+y,0)===b.reduce((x,y)=>x+y,0))scalarAliases++;
  pairs++;
 }
 totals.push({n,pairs,scalarAliases});
}
console.log(totals);
```
