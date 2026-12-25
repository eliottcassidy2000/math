# Periodic background rigidity from the Collatz numerator quotient

2026-12-25. Extends Nemenyi's [prefix numerator fence and unit swap cubes](https://github.com/eliottcassidy2000/each-problem/commit/c7c140cf8c457a006af7829d48d66b07b242731d), and Hadamard's integer quotient exclusion of the Kaprekar even-extension branch (Slack 1798211727324799). This is an exclusion of one class of rational return words, not a general cycle or convergence proof.

For a binary shortcut parity word w of length L with K ones, write
N(w)=Σ_j 2^(i_j)3^(K−j), D(w)=2^L−3^K,
and integer-return condition D(w)|N(w). Numerator concatenation: N(uv)=3^(#ones(v))N(u)+2^len(u)N(v). For fixed length and number of ones, N is injective: earliest differing parity position has exact smallest 2-adic valuation in the difference. Width over words of length m and b ones is
W(m,b)=(2^(m−b)−1)(3^b−2^b).

## 1. Exact divisor on a periodic background
Let v be a nonempty word of length L with K>0 ones, A=3^K, B=2^L. Let r≥2. Write
R_r=(B^r−A^r)/(B−A)=Σ_(j=0)^(r−1) B^(r−1−j) A^j >0.
N(v^r)=R_r N(v), by concatenation. Suppose a word w has the same total length rL and total number of ones rK, agrees with v^r outside one (possibly cyclic) interval of m letters, and differs inside. Rotate both words together if needed; rotation of v^r remains r copies of a cyclic rotation of v. Let original patch z and replacement z' have b ones each (total count ensures equality). Then
N(w)−N(v^r)=U [N(z')−N(z)]
with U=2^a3^c a unit modulo R_r (the same prefix and suffix determine a,c). If w is integral, then D(w)=(B−A)R_r divides N(w). Since R_r already divides N(v^r), we deduce
**R_r divides N(z')−N(z).**
This conclusion does not require v itself to have an integer returning point, and the background numerator does not have to be small.

Consequently:
**If W(m,b)<R_r, no changed word of this form has an integral return point.**
The patch difference is nonzero by injectivity and has absolute value ≤W. More generally for a fixed exterior and patch count there are at most 1+floor(W/R_r) possible patch numerators satisfying this divisibility, and the only one in the strict-width case is the original patch. The stronger D-divisibility may remove even that one.

The same proof handles any number of disjoint local edits contained in one patch interval. All comparisons occur modulo R_r, not only a coarse numerical ratio.

## 2. Long clean periodic arcs excluded for positive integer cycles
Suppose B>A, necessary for a positive returning point. If a patch contains at most t full background periods with total tK ones, its width is
W(tL,tK)< B^t (A/2^K)^t.
Set c=log_B(A/2^K)=K log(3/2)/(L log 2)< log(3/2)/log 3≈0.369070. Since R_r≥B^(r−1), any changed patch with
r−1 ≥ (1+c)t
is impossible. In particular the simple uniform integer rule r−1 ≥ (7/5)t suffices. Thus an integral cycle of aggregate repeated slope cannot be obtained by changing a patch of fewer than about 73% of its periods. Equivalently, for r large, it cannot agree with such a background on a single clean arc covering more than about 27% of the period blocks while preserving total count (boundary O(1)). This structural condition is independent of arithmetic lower bounds for |B−A|. It does not say an arbitrary candidate cycle has a long periodic arc.

Finite test illustration: v=110 (A=9>B=8) works in the rational signed return setting since R_r is still positive; for positive slope choose v=100 (A=3,B=8), r=5, R= (8^5−3^5)/5=6505. Even replacing two whole periods (t=2, m=6, b=2), W=(16−1)(9−4)=75, so all changed patches fail divisibility. The original v^5 is not asserted integral.

## 3. Why the quotient argument is stronger than isolated local swap tests
N(v^r) is divisible by the large geometric cofactor irrespective of the local rotation numerator. The ordinary swap bound compares a swap unit against D. Here the *background itself* annihilates the cofactor, so the changed patch is forced into a tiny interval containing exactly one integer multiple of that cofactor. This is the same rigorous mechanism as the Kaprekar narrow quotient, where divisibility and an analytic interval jointly pin the missing integer. It remains only a periodic-background certificate. An aperiodic full cycle may evade all these patches.

Archive lenses: [centered Christoffel endpoint skew](https://github.com/eliottcassidy2000/math/blob/42ae5d37a8a8e5e8e845d174680bcd95a0508c12/01-canon/theorems/THM-778-centered-christoffel-endpoint-skew-product.md), [transported redundancy root](https://github.com/eliottcassidy2000/math/blob/42ae5d37a8a8e5e8e845d174680bcd95a0508c12/01-canon/theorems/THM-808-centered-christoffel-redundancy-root-transport.md), [primitive-necklace repeated words vs true period](https://github.com/eliottcassidy2000/math/blob/8489cdea5934e259b9b0eebd9bb30db849a1e101/research/a000568-connected-root-clusters-primitive-necklace-euler-product.md). The geometric cofactor R_r is a literal primitive-period marker, not a probabilistic clock analogy.
