# The full-future Gilbreath KL divergence is a binary digit product

**PROVED for iid cap-two input with fair parity.** Let F_n be the conditional entire forecast after n left-edge zeros. Set q=P(input=2 | input even), t=1−2q, 0<q<1. List the set-bit positions of the signed difference δ=n'−n as b₀<b₁<… (use its 2-adic expansion when δ<0). Then
```text
KL(F_n' || F_n) = q log((1−q)/q) [ Π_j(1 + t^(2^j) 2^(−2^b_j)) − 1 ].
```
To reverse the directed divergence, replace δ by −δ. This includes [the dyadic-shift calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/5cee4d1729fc81c9591afb5c7a6a7ab6e0c55c1b), and applies to arbitrary signed shifts, not only powers of two. For δ=0 the product is empty. For q=1/2 the value is zero. This is a binary digit factorization, not a prime-number Euler product or a conjecture about real prime gaps.

## Proof

Use the [exact mixture and relative chart](https://github.com/eliottcassidy2000/math/commit/965a5076d35cd11d45a879f85e50fa0cd8640daa): conditional on the first odd position J=j, the only nontrivial comparison is between M_δ B_j and B_j, where B_j is Ber(q)^j and M_δ multiplies by (1+z)^δ modulo z^j. Since M_δ is a bijection, the entropy term cancels. Cross-entropy with B_j is additive in individual coordinates. If K_i counts the submasks of δ at most i, coordinate i is the XOR of K_i independent bits and its new mean is (1−t^K_i)/2. The change in cross-entropy at coordinate i is
```text
log((1−q)/q) (t−t^K_i)/2 = q log((1−q)/q) Σ_(m=1,...,K_i−1) t^m .
```
Lucas applies to signed δ by truncating to a sufficiently long 2-adic prefix; in the formal power series ring each selected bit contributes a factor (1+z^(2^b_j)).

Write a_m for the increasing list of submasks (a₀=0). The compressed binary digits of m pick out the original positions: a_m=Σ_j bit_j(m) 2^b_j. Since P(J>i)=2^(−i−1), average the coordinate contribution with that weight. Summing over i≥a_m produces exactly 2^(−a_m). The bracket is now Σ_(m≥1) t^m 2^(−a_m), which factors digit by digit into the displayed product minus its constant 1. All changes of summation converge absolutely: a_m≥m and |t|<1. The split is over the disjoint observable J strata; there is no infinite-even atom.

## Consequences and boundary

- For δ=d=2^r there is one factor and the bracket is t 2^−d. For δ=−d its bit positions are r,r+1,… and the factors telescope using Π_(j≥0)(1+x^(2^j))=1/(1−x), x=t2^−d. This also checks the order of the two KL arguments.
- At fixed q, uniformly in all nonzero δ with lowest set bit d=2^v₂(δ), the bracket is t 2^−d + O(2^−2d). Indeed the next possible bit position contributes an exponent ≥2d, and products of all further factors are bounded by a geometric tail. Thus all higher digits together have a smaller-order effect, even when δ is negative. If |t| approaches zero as well, the remainder is O(t²2^−2d) uniformly, since each further factor begins at t² or higher.
- The archive mechanism is [Ducci’s marked 1+z clock](https://github.com/eliottcassidy2000/math/commit/b736aa69c1729b9c7d7df1a008a02c9080ad8ffc), but here an invertible chart cancels entropy and a geometric stopping rule converts cross-entropy into a submask enumeration. It is not valid to apply the product to a prime tape without proving that the two distributional ingredients apply.

## Finite identity replay

For each signed δ from −64 to 64 and each truncation J=1,…,12, compute all K_i using residues modulo 2^12 and compare the truncated character sum directly with the sum over nonzero submasks a<J, weighting each by 2^−a−2^−J. This is the exact finite geometric tail identity. The replay uses dyadic q=1/4 and 3/4 in exact scaled integers.

```js
let checks=0;
for (const t of [1n,-1n]) for(let delta=-64;delta<=64;delta++) for(let J=1;J<=12;J++){
 const mask=delta&4095, a=[];
 for(let i=0;i<J;i++)if((i&mask)===i)a.push(i);
 // common denominator 2^(2J).
 const p=m=>t**BigInt(m);
 let lhs=0n,rhs=0n;
 for(let i=0;i<J;i++)for(let m=1;m<a.filter(s=>s<=i).length;m++)
   lhs+=p(m)*(1n<<BigInt(2*J-i-1-m));
 for(let m=1;m<a.length;m++)
   rhs+=p(m)*((1n<<BigInt(2*J-m-a[m]))-(1n<<BigInt(J-m)));
 if(lhs!==rhs)throw [t,delta,J];
 checks++;
}
console.log(checks);
```
