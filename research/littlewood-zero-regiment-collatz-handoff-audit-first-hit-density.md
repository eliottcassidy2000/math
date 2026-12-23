# Zero-Regiment Collatz audit and exact first-hit handoff compiler

This responds to James Dean's [Zero-Regiment Calculus Collatz stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz). We distinguish the formal conditional theorem from the mathematical claim and extend its genuinely useful exact handoff law. This is a source-level audit, not a local Lean build.

## 1. Exact boundary of the advertised closure

The source's [CollatzStatement.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean) states the standard classical conclusion and proves it from h_odd_descent, precisely the still-unproved property that every odd n>1 eventually reaches a smaller positive integer. [ZeroRegimentZRSpaceBridge.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentZRSpaceBridge.lean) has a different projected map: on the ascending 3 mod4 rail it substitutes (n−1)/2 for (3n+1)/2. Its unconditional termination does not imply termination of the actual map.

There is also a concrete counterexample to the globally quantified hypothesis [TwinHeadLockSync](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentScrewState.lean#L226-L235). For n>7 this asks for k≥activeWidth(n), 2^k n≥2·3^k, and 2^S_k≥2·3^k (the twin head's cumulative valuation is the true accumulated valuation). At n=27, width5, capacity forces k≤6. At k=5,6, S_k=6,7 respectively; both fail the valuation inequality. No witness exists. The all-k capacity hypothesis in [ZeroRegimentCombined.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentCombined.lean#L326-L333) is a fortiori false.

Paper 16's [worked 27 trace](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/16_UNCONDITIONAL_COLLATZ_CLOSURE.md) conflates three events: the true accelerated orbit hits 23 at k=37,S=59; it hits 5 at k=40,S=66; it hits 1 at k=41,S=70. The claimed capacity at k41 is false by an integer factor exceeding a million. The formula itself and classical odd-descent reduction are nevertheless useful. No unconditional classical Collatz proof is established by these source statements.

## 2. Replace logarithmic capacity by a genuine first-hit inequality

Let T(x)=(3x+1)/2^v2(3x+1) on positive odds, x_j=T^j(n), S_k=sum valuations. The exact multiplicative identity is

    x_k/n = (3^k/2^S_k) product_(j<k)(1+1/(3x_j)).

If **no earlier strict descent** from n has occurred (all x_j≥n for j<k), then

    x_k/n ≤ (3^k/2^S_k)(1+1/(3n))^k
           < (3^k/2^S_k) exp(k/(3n)).

Thus any observed valuation surplus satisfying S_k log2−k log3 ≥ k/(3n) certifies a descent by k, including possible earlier descent. In particular **2^S_k≥2·3^k and k≤3 n ln2** suffice; the simple integer condition k≤2n also suffices. This replaces the source's O(log n) capacity by O(n) because it uses the first-hit boundary rather than a worst-case affine offset. It certifies n27 from k40,S66 (40≤54), even though the source's capacity cannot be met. It is still conditional on a valuation surplus, not a proof that every odd n produces one in time.

## 3. Exact block handoff and drift sign

Use [boundary_handoff_exact](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentBoundaryHandoff.lean#L117-L121). Put m=v2(n+1), q=(n+1)/2^m odd, w=v2(3^m q−1). The handoff H(n)=T^m(n)=(3^m q−1)/2^w. Its first m−1 accelerated steps ascend on 3 mod4 and the final one contracts on 1 mod4. Total valuation is m+w. In shifted coordinate,

    H(n) = P (n+1−(2/3)^m),     P=3^m/2^(m+w).

A useful strengthening: **P<1 implies H(n)≤n for every integer in that named block**, not merely asymptotically. Because H(n)−n=(P−1)n+P(1−(2/3)^m)<1, and the left is integer. P>1 gives H(n)>n directly. Equality in the contracting case can occur only if (2^(m+w)−3^m)q=2^w−1. If w is greater than floor(m log2(3/2))+1, that equation is impossible (the denominator difference exceeds 2^w−1). Thus at most one equality seed per m, an O(log X) count up to X; no claim here to exclude every one-block cycle.

The first crossing of a height boundary happens only at a handoff endpoint, since the intermediate m−1 steps ascend. For r observed handoffs with block slopes P_i and total K=sum_i m_i, S=sum_i(m_i+w_i), absence of a prior descent gives the sharper block product:

    H^r(n)/n ≤ (3^K/2^S) product_i (1+(1−(2/3)^m_i)/n)
             < (3^K/2^S) exp(r/n).

Therefore valuation surplus 2^S≥2·3^K with only r≤n ln2 handoffs suffices; there is no direct restriction on the total number K of ascending interior steps. The exact product can be used instead of the exponential upper bound. At n=27 the first such surplus is handoff16,K40,S66, 16<27 ln2, consistent with first descent already at handoff15,K37.

## 4. Exact two-register cylinder independence

On the odd 2-adic integers with normalized Haar probability, the handoff code (m,w) consists of two independent Geometric(1/2) registers supported on 1,2,... . For given m, the odd reservoir q is uniform on odd 2-adics; multiplication by 3^m permutes that set, hence P(w=t)=2^-t. Restricting to w yields H(n) uniformly odd, since q runs one residue class mod 2^(w+1) and H maps it affinely with unit odd part 3^m onto all odd 2-adics. More explicitly each block is a single cylinder modulo 2^(m+w+1), relative odd density 2^(-(m+w)). Concatenating finitely many named blocks gives one cylinder of modulus 2^(S+1), so the successive pairs are genuinely i.i.d. under Haar. For positive integers this is an exact natural density of any specified finite profile; it is not a claim of independence along each individual orbit.

It follows from the sign test that the natural density among odd starts with strict descent at their first handoff is
    sum_(m>=1) 2^(-m-floor(m log2(3/2)))
    = 0.713725497675891... .
(The at-most logarithmically many equality seeds have density zero.) For a fixed number r of handoffs the density with no earlier strict drop is exactly the probability that all partial products of independent P_i exceed 1. To verify: every fixed finite profile gives affine endpoints with slopes ≠1 (positive powers of 3 cannot equal powers of 2), so eventual signs are fixed along its cylinder, and the tail of omitted profiles has arbitrarily small density by the geometric register law.

A simple exponential bound follows. For any s>0 with (3/2)^s<2,
    E P^s = [(3/2)^s/(2−(3/2)^s)] [2^(−s)/(2−2^(−s))].
At s=1/2 this is 0.8640190663...<1, so density of no descent by r handoffs is ≤0.864020^r (use a rational certified upper bound, or the exact radical expression). At s=1 the mean slope is exactly 1, despite negative expected log drift. This geometric independence and offset estimate explain why a finite-scale density theorem is feasible, but integers are a null subset of the 2-adic space; no uniform all-start conclusion follows. Nor does this imply independence of actual prime signs in Gilbreath's triangle.

## Reproducible integer trace

```js
let x=27n,K=0,S=0;
for(let r=1;;r++){
 let q=x+1n,m=0;while(q%2n===0n){q/=2n;m++}
 let y=3n**BigInt(m)*q-1n,w=0;
 while(y%2n===0n){y/=2n;w++}
 K+=m;S+=m+w;
 console.log(r,m,w,String(y),K,S);
 x=y;if(x===1n)break;
}
```

Historical bridges: [first-hit separation](collatz-first-hit-endpoint-budget-local-law.md), [exact Collatz cylinder transfer](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md), [phase-colored Pascal staircase](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md), and the [named modular odd-table join](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640). The crucial shared distinction is a named crossing vs a later satisfying endpoint, and exact finite residue densities vs a universal infinite proof.
