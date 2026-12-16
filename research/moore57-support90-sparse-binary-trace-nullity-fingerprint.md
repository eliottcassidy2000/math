# Sparse trace-nullity banks distinguish the full Moore support-cycle census

The [binary doubling census](https://github.com/eliottcassidy2000/math/blob/0e0097c7cd079aae7414bff6d099cd0675433be7/research/moore57-support90-sparse-cycle-nullities-recover-doubling-census.md) distinguishes powers of two and divisibility by three, but leaves examples with distinct determinant units. Keeping other odd cyclotomic trace factors gives a binary-only alternative to the exact determinant fingerprints: **12 fixed nullity probes distinguish all 643 possible lists on one sign, and 21 distinguish all 102,928 pooled lists**. Neither bound is asserted optimal. No large integer determinant or dense packet Gram is required. The input is the sparse cycle adjacency C (on one sign or both), recovered from the marked grid if an equality layout is supplied.

## General trace probes

For odd q>1 let g_q(T) be the monic polynomial whose distinct roots are ζ+ζ⁻¹, with ζ ranging over primitive q-th roots in the algebraic closure of F₂, taking exactly one from each inverse pair. Frobenius permutes these traces, so g_q lies in F₂[T] and has degree φ(q)/2. The normalized read is
```
A(q,h) = nullity(g_q(C)^h)/φ(q)     (q>1).
```
For q=1 use the component count A(1,1); for even h use A(1,h)=nullity(C^(h/2)), as in the doubling census.

For every cycle of length ℓ, with cyclic shift S, C=S+S⁻¹. Pulling g_q back to the S coordinate (and clearing the S monomial) gives precisely the roots of exact order q, all simple: the trace derivative is 1−S⁻² and does not vanish at those nontrivial odd roots. The polynomial S^ℓ−1 is the 2^v₂(ℓ)-th power of its odd-part factor. The gcd-degree formula for nullity therefore gives
```
A(q,h)=Σ_{q|ℓ} min(h,2^v₂(ℓ)).
```
At q=1 the trace has a double root at 1, accounting for the half-power in the chosen definition. For example the two lists (5,13,27) and (5,19,21) indistinguishable to the old doubling census separate already at A(7,1): 0 versus 1.

The two verified banks (entries are (q,h)) are:
```
one sign: [[1,32],[3,4],[5,1],[1,1],[7,1],[11,1],[9,1],[3,1],[5,2],[13,1],[19,1],[11,2]]
pooled:   [[1,32],[3,8],[5,4],[1,1],[7,2],[9,1],[1,2],[11,1],[5,1],[3,1],[13,1],[17,1],[1,4],[19,1],[1,16],[27,1],[11,2],[23,1],[15,1],[15,2],[21,1]]
```
The component count may be evaluated by the sparse vertex-edge incidence rank, and the other probes can be applied as polynomials in the sparse cycle operator. These are counts of scalar nullity probes, not counts of individual matrix entries or algorithmic complexity bounds. In particular an exact determinant-bit record and a nullity probe budget count different objects. Once the cycle list is distinguished, the [unit recurrences](https://github.com/eliottcassidy2000/math/blob/eee62279385bd4ecdbcc46179f6121ee11b7f8d8/research/moore57-support90-normalized-determinant-unit-at-target-precision.md) compute the missing odd parts at the requested precision.

This is the same distinction between a single dyadic prism and the bank of named prime directions in the [marked cyclotomic atlas](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/rule90-all-odd-side-prime-smith-conductor-recursion.md). It distinguishes symbolic cycle censuses, not full adjacency or actual Moore realizations.

## Exact finite check

```js
const parts=[];
function rec(n,lo,a){
  if(!n){parts.push(a);return;}
  for(let j=lo;j<=n;j++)if(j===n||n-j>=j)rec(n-j,j,[...a,j]);
}
rec(45,5,[]);
const pooled=new Map;
for(let i=0;i<parts.length;i++)for(let j=i;j<parts.length;j++){
  const a=[...parts[i],...parts[j]].sort((x,y)=>x-y);pooled.set(a.join(),a);
}
const probes=[[[1,32],[3,4],[5,1],[1,1],[7,1],[11,1],[9,1],[3,1],[5,2],[13,1],[19,1],[11,2]],[[1,32],[3,8],[5,4],[1,1],[7,2],[9,1],[1,2],[11,1],[5,1],[3,1],[13,1],[17,1],[1,4],[19,1],[1,16],[27,1],[11,2],[23,1],[15,1],[15,2],[21,1]]];
for(let [i,coll] of [parts,[...pooled.values()]].entries()){
  const seen=new Set;
  for(let a of coll){
    const key=probes[i].map(([q,h])=>a.reduce((s,l)=>
      s+(l%q===0?Math.min(h,l&-l):0),0)).join();
    if(seen.has(key))throw Error('collision');
    seen.add(key);
  }
  if(seen.size!==[643,102928][i])throw Error('census');
}
```
