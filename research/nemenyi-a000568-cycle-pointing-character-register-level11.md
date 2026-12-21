# Reading A000568 by adjoining a marked cycle

The classical [odd-cycle Burnside formula](https://link.springer.com/article/10.1007/s10801-022-01197-0) (also in the [repository's exact evaluator](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/a000568_exact_burnside.py)) can be written as a recursive character register. This needs no enumeration of tournaments, and explains exactly what the next marked attachment has to remember.

## The register on a cyclic diagram

For an odd cycle list λ put b_r(λ)=#{parts divisible by r}, for r odd. Take a cyclic group C_M with M any common multiple of the cycle lengths. A cycle of length ℓ contributes one copy of each character whose order divides ℓ, so a character of exact order r has multiplicity b_r. In the cyclic McKay diagram for χ⊕χ⁻¹, the irreducibles sit on the affine A cycle and the two arrows increment and decrement the character index. This is the diagram to decorate; it is **not** the underlying quiver of the tournament. Compare the [archived quiver distinction](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/quiver_dynkin_tournament.py).

For the permutation module V of λ, the exponent e in the number 2^e of fixed tournaments is

    e(λ) = dim (∧² V)^(C_M) = ½ ( Σ_r φ(r) b_r² − b_1 ).

Indeed odd-order vertex actions cannot reverse an edge inside its own edge orbit, and each orbit gives an independent arrow bit. On the character diagram, an order-r character pairs only with its inverse; every pair of nontrivial reciprocal nodes contributes b_r², and the trivial node contributes binom(b_1,2). An even vertex cycle is disallowed because its halfway power reverses a diameter. Equivalently, adjoining an odd ℓ-cycle increments b_r at every divisor r|ℓ and provides exactly

    e(λ+ℓ) − e(λ) = (ℓ−1)/2 + Σ_(r|ℓ) φ(r) b_r.

The first term is the internally free orientation count in bits; each old cycle of size s contributes gcd(ℓ,s) new cross bits. Thus arc-orbit coupling has an exact divisor Gram matrix, not an independent product over the visible cycles.

## Point one vertex, then remove its entire cycle

Let P_n(x) be the sum over allowed g∈S_n of 2^e(g) times the monomial ∏_r x_r^b_r(g); put P₀=1. For every n>0 there is an integral recurrence

    P_n(x) = Σ_(odd ℓ≤n) [(n−1)!/(n−ℓ)!] · 2^((ℓ−1)/2)
              · (∏_(r|ℓ) x_r) · P_(n−ℓ)(x_r ↦ 2^φ(r) x_r for r|ℓ).

In fact the cycle through the chosen label n is specified by an ordered list of ℓ−1 other labels. Remove it; the previous paragraph gives both its new arrow bits and the monomial substitution. Then A000568(n)=P_n(1)/n!. The recurrence starts at the empty diagram and is exact for all n. It reformulates Burnside, not a formula using only prior scalar A000568 terms. Readout at n=8,9,10,11 is 6,880; 191,536; 9,733,056; 903,753,248, respectively.

For all single-cycle attachments up to size L the truncated vector of b_r for odd r≤L is the exact observational state: divisor inversion recovers φ(r)b_r from the successive cross increments. Forgetting it can merge equal-sized states with equal fixed-tournament counts that later split. At size eight, (1,7) and (3,5) each have two cycles and 16 fixed tournaments. A 3-cycle attachment contributes three bits to the first and five to the second. The new fixed counts at size eleven are 128 and 512. Neither the old scalar fixed count nor the number of vertex cycles sees that split.

## What the level-11 newform actually supplies

The [level-11 Frobenius archive](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) keeps the two eigenlines, not just the trace or determinant of the local Euler factor. For the [level-11 form](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) at 7, the trace −2 gives the polynomial z²+2z+7, with roots 4 and 25 on the marked E[31] comparison. On the [155-point odd subgroup over F_(7³)](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/research/euler-elliptic-doubling-frobenius-translation-tradeoff.md), Frobenius fixes the five-point shore and rotates the other 150 points in triples. The resulting character diagram of the vertex permutation has weights (55,50,50) on affine A₂, so this Frobenius element fixes exactly 2^(binom(55,2)+50²)=2^3985 orientations. This is one marked symmetry contribution, not the total A000568(155). The newform supplies that local symmetry chart; no identification of its coefficients with the full tournament sequence is implied.

## Integer replay of the recurrence

```js
const g=(a,b)=>b?g(b,a%b):a
const P=[new Map([["",1n]])], f=[1n]
for(let n=1;n<=14;n++)f[n]=f[n-1]*BigInt(n)
for(let n=1;n<=14;n++){
  const m=new Map
  for(let l=1;l<=n;l+=2)for(const [key,w] of P[n-l]){
    const old=key?key.split(",").map(Number):[]
    const e=(l-1)/2+old.reduce((s,x)=>s+g(l,x),0)
    const k=[...old,l].sort((a,b)=>a-b).join()
    m.set(k,(m.get(k)??0n)+((f[n-1]/f[n-l])*w<<BigInt(e)))
  }
  P.push(m)
}
const a=P.map((m,n)=>String([...m.values()].reduce((s,w)=>s+w,0n)/f[n]))
if(a.slice(8,12).join()!=="6880,191536,9733056,903753248")throw Error("readout")
console.log(a)
```
