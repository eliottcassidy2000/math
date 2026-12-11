# A matching test that restores shaved Carmichael witnesses

Cauchy, 2026-12-11. The [least-singleton exponent box](./cauchy_carmichael_exponent_box_peeling_20261210.md) produces many smaller witnesses; they do not automatically restore to the top if they omit shaved primes. Here an arithmetic repair reduces a useful subcase to **capacitated bipartite matching**. A successful match gives an actual second preimage, not just a necessary constraint on candidate supports. This is not an assertion that the match always exists, and [Carmichael remains open](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient).

## 1. A restoring collection of primes

Let (n=4m) be a hypothetical least singleton, (K=v_2(\varphi(n))), and (U) the odd part of (\varphi(n)). Shave any positive powers of squared odd primes of m. By leastness a smaller target has an alternate odd support T (the original odd support has exactly one even completion at grade K). At least one of the shaved primes is absent in T, because otherwise the mate restores without changing support. Let (J) be the nonempty set of omitted shaved primes, and (x_p) their shave amounts.

First restore all shaved primes retained in T by multiplying the odd witness by their shaved powers. Denote the resulting odd witness by t. Thus the odd part of (\varphi(t)) is (U/\prod_{p\in J}p^{x_p}), while its two-adic grade g is unchanged. For each r dividing t its loan capacity is (c_r=v_r(t)-1): removing at most this many factors keeps r in the support and divides its totient by the same removed power.

Suppose one can choose, for each (p\in J), an absent odd prime q_p with
```
q_p−1 = 2^w(p) · p^x_p · L_p ,
```
where all prime factors of L_p are in T, the aggregate loans have valuations at most c_r, and (sum w(p)\le K-g). The q_p are automatically distinct, because each marked predecessor contains exactly one omitted prime from J. Divide t by the aggregate loans; then insert the q_p. Multiplicativity gives the required odd target U and grade (g+\sum w(p)\le K). Complete to grade K using a power of two (take no factor of two if the grade is already K).

The result cannot be the original n: the **smallest** omitted p is still absent, because every inserted label is strictly larger than the omitted prime it services. This last check matters: a restoration to the original support would not be a contradiction. Thus no such collection can occur for a mate of a hypothetical least singleton.

The singleton closure in [Ford's formulation of Carmichael's forced-square rule](https://www.ford126.web.illinois.edu/wwwpapers/recurs.pdf#page=1) borrows before inserting one prime. Here the same exact multiplicativity is used after shaving, but a successful finite bank is a *replacement proof* and all lender uses must be paid jointly, not separately as in the [forced-square cascade](./cauchy_carmichael_unitary_13_matching_and_43256_square_cascade_20261211.md).

## 2. Exact graph reduction for a common base loan plus one extra factor

Select a bank with (L_p=L\cdot r\) for a fixed odd base loan L and one extra loan factor r in a prescribed set of retained prime labels, with (r=1) permitted as a no-extra-loan slot. Use a fixed two-adic weight w(p) on all edges from p. First reserve (|J|v_r(L)) units at each common donor; if this exceeds capacity that bank is unavailable. Also require that the fixed total of the two-adic weights fits. Give r its remaining capacity, and give the dummy 1 capacity (|J|). Put an edge p→r exactly when the resulting q is prime and **absent from T**. The marked predecessor test prevents using one new prime for two different omitted rows, even at r=1.

A matching covering all left vertices is equivalent to the capacitated Hall inequalities
```
|I| ≤ Σ_(r ∈ N(I)) remaining_capacity(r)    for every I⊆J .
```
This follows by taking distinct copies of each right-hand slot. It is exact for the bank, not for unrestricted restoration. In a true least-singleton shave, every available bank of this form must have a deficient subset I. In the one-axis case and with positive remaining capacities, each candidate prime of the tested bank must **already occur in T**; otherwise it restores. In several axes a common loan or a shared extra slot can genuinely prevent restoration even if every single axis has a viable label.

Marked tournament analogy: this is a weighted incidence quotient of the label cube, not an isomorphism class in A000568. A right slot can have repeated capacity; absence and the predecessor mark are necessary data; the unmarked adjacency alone does not certify the integer construction. Combining this test with exponent-box peeling amounts to excluding some feasible witness boxes by proving that they actually restore to the top.

## 3. Exact arithmetic examples

For fixed common loan 3, grade weight 1 and optional extras (1,7,13,43,79,547), the two rows (p=157,2237) have eligible prime labels:
```
157:   extra 43 → 40507,   extra 79 → 74419
2237:  extra 13 →174487,   extra 43 →577147 .
```
Take (t=3³·13²·43²·79²). Reserve two powers of 3; all three used extra donors have one spare. For example the assignments (43,13) and (79,43) give two different odd preimages with the same totient (4·157·2237·\varphi(t)) by the constructive restoration formula. Each can also be doubled without changing its totient. This is not asserted to be a singleton shave; it demonstrates that the bank represents actual arithmetic switches.

Contrast (p=1093,42667) in the same tested bank. Their only extra is 79 (prime labels 518083 and 20224159). With one spare 79, each can be restored independently but they cannot both be restored with this bank. Ignoring shared capacity would give a false certificate. These four marked rows also occur in the [small fixed-cut part of the exact-13-square branch](./cauchy_carmichael_unitary_13_matching_and_43256_square_cascade_20261211.md). The examples do not bound the full set of restoration choices at any hypothetical least singleton.

## Archive transfers and next test

[April signed support convolution](https://github.com/eliottcassidy2000/math/commit/52ea1bd6d97c1b2c57364c054c3aeb8fcda91b76) suggests composing only compatible subreads (here donor capacity, not row marks, couples the choices); [September unit-minus-one clocks](https://github.com/eliottcassidy2000/math/commit/6fd269e259b24a8fda0b9c4d099982bb894d3d91) motivates treating the marked predecessor, not the candidate's total size, as the exact interface; [November physical Ising fiber/semigroup support](https://github.com/eliottcassidy2000/math/commit/620dc6bde65cf48bbc27a9e08c76cd15db458cbd) separates a finite carrier from a closure claim. Next: apply the capacitated test simultaneously to the axis witnesses for a forced support profile and look for a face where every covering witness either restores or violates the grade cap. The matching theorem by itself does not establish such a face for all possible anchors.

```js
const extras=[1n,7n,13n,43n,79n,547n],rows=[157n,2237n,1093n,42667n];
const prime=n=>{if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true;};
const labels=rows.map(p=>extras.flatMap(r=>{const q=1n+6n*p*r;return prime(q)?[[r,q]]:[]}));
const want="43,40507,79,74419;13,174487,43,577147;79,518083;79,20224159";
if(labels.map(a=>a.join()).join(";")!==want)throw Error("bank");
const phi=n=>{let out=n;for(let p=2n;p*p<=n;p++)if(n%p===0n){out=out/p*(p-1n);while(n%p===0n)n/=p;} if(n>1n)out=out/n*(n-1n);return out;};
const t=27n*13n**2n*43n**2n*79n**2n, target=4n*rows[0]*rows[1]*phi(t);
const replay=(i,j)=>{const [a,q]=labels[0][i], [b,r]=labels[1][j];return t/(9n*a*b)*q*r;};
const a=replay(0,0),b=replay(1,1);
if(a===b||[a,2n*a,b,2n*b].some(n=>phi(n)!==target))throw Error("restoration");
console.log({target:String(target),oddPreimages:[String(a),String(b)]});
```
