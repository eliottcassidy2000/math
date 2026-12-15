# MC3 prime-power returns: the exact missing-ghost descent test

The MC3 reference in the archive is the cycle-division and cycle-return line based on [Bridoux–Crespelle–Phan–Richard, *Dividing sums of cycles in the semiring of functional digraphs*](https://arxiv.org/abs/2504.11943), continued by the [signed LCM gluing theorem](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md). The step below concerns its completed signed necklace carrier, not nonnegative division. [The all-prime first-ghost obstruction](https://github.com/eliottcassidy2000/math/blob/51e59a59f03de72074bb5766fd6182361217b6c8/research/witt-necklace-all-finite-gluings-no-global-integer-height.md) and [the prime-square single-defect example](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) are its two smallest sensor banks. Here is the full test, including a case where **every coprime-prime test passes** and integral descent still fails.

## First visible ancestor, immediate edge precision

Use the completed signed necklace W(Z), with ghost condition
```
G(n) ≡ G(n/q) mod q^v_q(n)  for q prime dividing n.
```
Take an anchor family containing at least one power of every prime. Let U be the visible indices (multiples of some anchor) and D its divisor-closed complement. Separately liftable reports that agree at pairwise LCMs determine integers V(n) on U. Any edge whose two endpoints lie in U obeys its congruence, because an anchor covering the smaller endpoint provides one integral lift containing both.

For s∈D and a prime q define B(s,q)=s q^j with the least j≥1 such that this index is visible. The missing index has exactly the following test:
```
find an integer g(s) with g(s) ≡ V(B(s,q)) mod q^(v_q(s)+1) for every prime q.
```
Necessity follows by telescoping up the q-ray: the first missing edge has that precision, and all subsequent edges have at least that much. **The individual tests at every missing index are sufficient together, with no further mixed-index choice.** If s and sq are both missing they have the same first visible index on the q-ray, and the two tests there imply g(sq)≡g(s) mod q^(v_q(s)+1). If sq is visible the test is directly the missing edge. Two visible endpoints were already checked. Thus the combined ghost list obeys the necklace criterion and descends integrally. Each g(s), if it exists, is unique because a difference would be divisible by every prime.

For the prime-square bank the missing indices are squarefree. For q not dividing s, the read is V(sq²) mod q; for q dividing s, it is V(sq) mod **q²**. They are not interchangeable. Coordinatewise bounded height of finite common lifts suffices (one bound for each missing coordinate, no common bound across coordinates is necessary): each bounded finite set of candidate integers has the finite intersection property for that index, and the individual tests then glue. A small height at the first ghost is insufficient.

## All coprime tests can pass without descent

For the prime-square bank specify profinite missing ghosts as follows: every missing index is zero except s=3, whose 3-adic component is 3 and whose other components are zero. The incoming missing edge from 1 to 3 is valid modulo 3. Build all visible ghosts as least nonnegative CRT representatives of their incoming congruences, reading the relevant component of any missing parent. This produces an honest profinite ghost list, with all visible values ordinary integers. Its reports are separately liftable integrally, by the same least-cycle divisibility argument as in the signed gluing theorem, and every finite collection glues.

Now for every squarefree s, and every q not dividing s, V(sq²)≡0 mod q. Indeed the q component at s is zero, including s=3 when q≠3. Thus all these coprime-prime tests accept g(s)=0 everywhere. But V(9)≡3 mod 9. The test at s=3 with q=3 forces 3 mod 9, incompatible with the uniquely forced integer 0. The defect is invisible to all coprime tests, not only to a finite truncation of them.

## Exact boundary cokernel

For each q-ray with q-free base m, let h be the first exponent with m q^h∈U. Only h>0 contributes a boundary port. Denote by H_D the group of integer arrays on D satisfying congruences on all edges internal to D. Then the obstruction group is
```
(Π_(q,m:h>0) Z/q^h Z) / δ(H_D),
δ(g)_(q,m) = g(m q^(h−1)) mod q^h.
```
The boundary vector read from the reports is V(m q^h) mod q^h. Necessity and the kernel follow by checking the one boundary edge on each ray. For surjectivity prescribe any boundary vector, set the q component at all invisible indices of that ray to one constant lift of its prescribed boundary value, and construct visible integers recursively by CRT. Internal invisible edges then hold componentwise. Every anchor report has a profinite preimage with integral report ghosts: its coefficients are rational and integral at every prime, hence integers. Its target h-bucket coefficient is divisible by the least source multiplicity g_a(h)=Π_(q|h)q^v_q(a), as seen from that profinite preimage, so the report has an integral preimage individually. The constructed reports therefore give the prescribed obstruction vector. This also shows where finite LCM gluing stops: it does not bound the chosen integer representative of each boundary class.

Compare the [marked wedge and strategy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0b2a6f44c1c7aa25ec2514765c40caca919ab1f1/abstract-concepts/frieze-wedge-unitary-crt-split-versus-strategy.md). There the discarded bit is an orientation; here the discarded information is the precision increment at primes already dividing the missing address. For source deobfuscation the useful question is which actual Project 11 coordinate and which actual transition precision a proposed height bound protects. The argument does not identify that carrier with W(Z), transfer signed gluing to nonnegative MC3 division, or prove a polynomial-hierarchy separation.
