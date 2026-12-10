# Tight local prefix depth is enough for bounded-rank Erdős #25

2026-12-10. A truncation corollary of [Euler's bounded-rank density argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796912717800869) and the seminar's extension from bounded exponents to a uniformly bounded prefix overlap. The full [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) question remains open.

For each prime p collect the distinct p-power residue classes used as that coordinate in any rule. They form a laminar family of cylinders in \(\mathbb Z_p\). Let \(d_p(x)\) be the number of these classes containing x, allowing infinity. Assume the moduli have bounded prime-factor rank and
\[
                 \lim_{D\to\infty}\sum_p
                 \operatorname{Haar}_{\mathbb Z_p}\{d_p>D\}=0.
\]
Then the activated avoidance set has a natural density, equal to Haar avoidance. In particular there is no need for a uniform depth bound (the depth may be unbounded at every prime).

**Proof.** Give a local tag its depth, one plus the number of its strict ancestors among used tags. This integer is finite since every ancestor has a smaller positive exponent. Tags of exact depth D+1 are prefix-free, and their measures sum to \(\Pr(d_p>D)\): every path with more hits has precisely one tag at that depth. Truncate the family by retaining rules all of whose local tags have depth at most D. The resulting tag system has overlap uniformly bounded by D, so the bounded-prefix-depth theorem gives its natural density equal to the corresponding Haar measure.

An integer n affected by a discarded rule must hit a depth-(D+1) ancestor tag at some prime. Its modulus \(p^e\) divides the original activated modulus, so it is at most n. Thus after activation it is contained in the union of the rank-one ancestor gates, each of which costs at most \(2X/p^e\) integers up to X (ignore gates with \(p^e>X\)). The normalized upper count of all discarded-rule activations is at most \(2\sum_p\Pr(d_p>D)\), uniformly in X. The Haar error is bounded by the same sum without factor two. Let D tend to infinity; this gives the asserted exact sandwich without requiring simultaneous control of all prime prefixes.

**Equivalent Haar interpretation.** The displayed hypothesis holds exactly when \(\sup_p d_p(X_p)<\infty\) almost surely for independent Haar coordinates. The forward implication is the union bound. Conversely the probability of the union of depth-D exceedances tends to zero by a.s. finiteness of the supremum. Independence gives \(\Pr(\text{none})=\prod_p(1-a_p(D))\) for \(a_p(D)=\Pr(d_p>D)\); once that product is positive, \(\sum_p a_p(D)\le-\log\Pr(\text{none})\), which tends to zero.

**Concrete nonuniform families.** If at each p all tags lie on at most W nested chains, with the same fixed W but unlimited chain lengths, then depth-(D+1) tags have exponent at least D+1 and number at most W, so their total mass summed over primes is at most \(W\sum_p p^{-(D+1)}\to0\). The same proof permits a prime-dependent chain budget \(W_p\) with \(W_p\le Cp^A\) for a fixed A, by domination by a convergent prime-power sum for all sufficiently large D. Distinct chains can have incompatible residues; this is not just the coherent single-prefix case.
