# Odd-prime fixed-width pooling on comparison-marked fold sectors

In [the unrestricted overlap calculation](https://github.com/eliottcassidy2000/math/blob/4aca119972cfa19d7d3bb9c1a87fa5b54e4e029a/research/weil-gilbreath-staggered-overlap-pascal-pooling.md), a large single width works only at binary precision: its coefficient polynomial is a power of X+1. Here the comparison signs are retained, like the [missing ordering mark in modular guard reads](https://github.com/eliottcassidy2000/math/blob/799f50fca0c3907af309115c69217bc13db8c88b/research/gilbreath-fractional-guard-residues-need-a-comparison-mark.md). On certain marked sectors, a sign change in the coordinates gives two linear factors, X−1 and X+1. At an odd prime p this allows large widths p^j and 2p^j, with exact cutoffs. This describes realizable synthetic integer fold sectors; it does not show that long comparison-marked sectors occur on actual consecutive primes.

## Which comparison rows give a constant-coefficient transfer?

On a strict sector write the fold as a^(d+1)_i = σ_(d,i)(a^(d)_(i+1)−a^(d)_i), with σ in {+1,−1}. Suppose each marked comparison row is constant or alternating: σ_(d,i)=s_d η_d^i. Put χ_0=τ_0=1, χ_(d+1)=χ_d η_d, τ_(d+1)=τ_d s_d χ_d, and b^(d)_i=τ_d χ_d^i a^(d)_i. Direct substitution makes a step exactly b^(d+1)=(E−χ_d)b^(d), where E shifts the index to the right. Thus the marked wall is, up to the known final global sign, a read with multiplier (X−1)^A(X+1)^B, with A and B counting the two types of steps and A+B the depth. Conversely, on every row supplying at least two update sites, a sitewise ±1 rephasing that makes both stencil coefficients independent of the site requires a geometric ±1 phase on the input row. If the next phase also has that form, the original comparison row must be constant or alternating. At one update site this condition is vacuous.

These sign sectors are nonempty as abstract positive tapes. Starting at any positive apex, reconstruct each parent by integrating the marked signed differences, choosing its first entry sufficiently large. Strict positivity holds throughout. An odd apex and an odd first entry at every reverse step yield the usual odd head and even tail at every level.

## Exact pool widths modulo p^k, p odd

Let n=A+B and read all width-w interval sums of the top row contained in the marked (n+1)-site cone. As before, universal recovery is equivalent to divisibility of the transfer multiplier by S_w(X)=1+X+⋯+X^(w−1) in (Z/p^k)[X]. Explicitly:

| Width | Condition |
|---|---|
| 1 | Always |
| 2 | B≥1 |
| p^j, j≥1 | A≥k(p−1)p^(j−1)+p^(j−1)−1 |
| 2p^j, j≥1 | the preceding A bound and B≥k(p−1)p^(j−1)+p^(j−1) |
| Any other width | Impossible universally |

For example mod 9, width 9 needs 14 factors X−1, and width 18 needs 14 such factors plus 15 factors X+1. This does not contradict the earlier unrestricted overlap obstruction: the reports here are on top-row entries and the comparison marks change the transfer polynomial.

**Proof.** Write w=p^j u with p∤u. Over F_p all distinct roots of X^u−1 occur in S_w except possibly +1; the multiplier has roots only at ±1, so u must be 1 or 2. For w=p^j, substitute Y=X−1. The factorization is a product of Φ_(p^r)(1+Y), 1≤r≤j. Each is monic of degree (p−1)p^(r−1), is a pure power of Y modulo p and has constant p. Let h=p^(j−1) and H=(p−1)h. Weight Y by 1 and p by H. In the last factor exactly its leading term and its constant have least weight; earlier factors have only their leading term at minimum weight (their minima are strictly below H). Hence the product has initial form Y^(H+h−1)+pY^(h−1). Monic reduction never decreases weight, and its unique weight-preserving move drops the exponent by H and adds a factor −p. Since the largest canonical exponent is H+h−2, Y^A vanishes modulo p^k precisely from A=kH+h−1 onward: the preceding exponent reduces to (−p)^(k−1)Y^(H+h−2) plus strictly heavier terms.

For w=2p^j the factorization S_w=S_(p^j)(X)(X^(p^j)+1) has relatively prime factors modulo p and thus modulo p^k. In the second factor substitute X↦−X to reduce to X^(p^j)−1, i.e. one extra factor Y in the above product. This moves the cutoff up by one. On either side the other linear factor is a unit. This proves the table.

The necessity is not limited to linear decoders. A nonzero remainder yields an indistinguishable residue-word pair via the recurrence S_w(E)z=0. Take a strictly realizable integral tape in the prescribed sector, scale it by a sufficiently large multiple of 2p^k, then perturb by bounded representatives carrying the chosen residues (and, if desired, the prescribed top-row parity by CRT). All strict comparison inequalities survive with the same marks, so the different target residues persist even among genuine positive fold tapes with that sign chart. This argument cannot supply the consecutive-prime restriction.

The [Rule 90 gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) motivates the spatial sign character; the [antipodal CRT trade](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md) explains why the comparison mark cannot simply be dropped; the prime-specific [short-cluster run result](https://github.com/eliottcassidy2000/math/blob/33b398c93bff38bfb6b9bed6ff975c76c696e580/research/weil-gilbreath-growing-modulus-short-cluster-zero-runs.md) separates this register theorem from distribution of actual prime runs.

```js

function test(w,p,k,A,B) {
  const mod=p**k;
  let f=Array(w-1).fill(0);f[0]=1;
  function mult(s){
    const c=f.at(-1);
    f=f.map((x,i)=>((s*x+(f[i-1]??0)-c)%mod+mod)%mod);
  }
  for(let i=0;i<A;i++)mult(-1);
  for(let i=0;i<B;i++)mult(1);
  return f.every(x=>!x);
}
for(let p of [3,5,7])for(let j=1;j<=2;j++)for(let k=1;k<=4;k++){
 const h=p**(j-1), d=(p-1)*h, a=k*d+h-1, b=a+1;
 if(!test(p*h,p,k,a,6)||test(p*h,p,k,a-1,6))throw Error("odd width");
 if(!test(2*p*h,p,k,a,b)||test(2*p*h,p,k,a-1,b)||test(2*p*h,p,k,a,b-1))throw Error("even width");
}
```
