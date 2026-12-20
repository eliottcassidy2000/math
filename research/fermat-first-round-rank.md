# A rank test after one squaring and one Collatz choice

**PROVED.** For \(k=2^n,\ n\ge3,\ P=2^k+1\), let \(U=(\mathbb Z/P)^\times\). Put a chip at each unit, square all starts modulo \(P\), and from each resulting location \(w\) send one copy to \(w\) and another to \((3/4)w\). Let \(a(x)\) be the parity of the digits in the binary count at \(x\). This is the unit-start first round of the [Nim counter](fermat-nim-counter.md) before summing the rotations.

Put \(Q=\operatorname{rad}(P)\) and \(r=\omega(P)\), the number of distinct prime divisors. The binary matrix of **additive** translates has exact rank
\[
         \boxed{\operatorname{rank}_{\mathbb F_2}
          \big(a(i+j)\big)_{i,j\bmod P}
                        =\frac{\varphi(Q)}{2^{r-1}}.}           \tag{1}
\]
In particular it has rank \(2^k\) at a prime and strictly less than \(2^{k-1}\) at a composite. The composite inequality uses \(r\ge2\) as in the [first-round calculation](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle). This is a second rank dichotomy for the same decision as the [temporal one](fermat-rule90-tripling.md), with a different matrix and a different mechanism. A proof of a second independent null vector here for every \(n\ge33\) would suffice. It is **OPEN**.

## Why the first round is already invariant

Each unit square has exactly \(2^r\) roots. The square classes of 1 and 3 are distinct by the Jacobi sign of 3, so the two piles never overlap. Thus
\[
       a(x)=[x\in U^2\cup 3U^2].
\]
The binary read matters because every occupied pile has even size. Also 2 is a square, with explicit square root \(2^{k/4}-2^{3k/4}\). Therefore \(a(2x)=a(3x)=a(x)\). The two piles become the identity class in
\[
                            V=U/(\langle2,3\rangle U^2),
\]
of size \(2^{r-1}\). Here and below the denominator is the product of the subgroup \(\langle2,3\rangle\) and \(U^2\). Summing rotations before the bit read multiplies the count by \(2k\), moving the set bit without changing parity.

More generally, for any binary function \(f\) on \(V\) with \(w\) nonzero values, lift it to units and extend by zero at nonunits. The corresponding additive matrix has rank
\[
                             w\,\varphi(Q)/|V|.                 \tag{2}
\]
In particular this also covers the histogram of the marks after one round. Neither (1) nor (2) assumes the half-rotation multiplier is visible at that depth.

## The Fourier image is a single translate

The class map factors modulo \(Q\) since the reduction kernel has odd order. On the squarefree modulus use a primitive \(Q\)-th root in characteristic two. By the Chinese remainder theorem the additive character splits into local ones, with a primitive \(p\)-th root \(\xi_p\) at each \(p\mid Q\). On nonzero residues modulo \(p\) use the two square classes, indexed by \(\epsilon=0,1\). Put
\[
        \gamma_{p,\epsilon}=\sum_{x\text{ in class }\epsilon}\xi_p^x .
\]
Both are binary since multiplication by 2 preserves the classes. Their sum is one, so exactly one is one. At a nonzero frequency the two entries are translated by its square class. At frequency zero both sums vanish since \((p-1)/2\) is even.

Consequently the transform vanishes on nonunits, and on unit frequencies is just a translation of \(f\) by the image in \(V\) of the vector of local winning bits. This follows by expanding in the indicators of the joint square classes and taking the product of the local sums. A change of primitive root realizes any desired common translation. In particular some one orientation fixes **all** the first-round functions simultaneously on \(Q\). Contrast the [higher phase calculation](fermat-fourier-toggle.md), where more than two local phases can interact.

For \(P=bQ\) the lift repeats each value on the \(b\) lifts of the residue modulo \(Q\). Summing the resulting geometric progression kills all frequencies except multiples of \(b\), where the multiplier is \(b=1\) in characteristic two. On that frequency layer we recover the transform on \(Q\). Thus the number of nonzero frequencies is exactly the right side of (2). Reversing the columns gives a circulant, whose eigenvalues are the Fourier values since the modulus is odd. Field extension preserves rank. This proves (1) and (2).

## A two-term null vector need not exist

The all-ones vector is always in the kernel, by even support size. If \(P\) has a repeated prime factor then the word has period \(Q<P\), giving repeated columns. At a squarefree composite, however, the transform has a nonempty support consisting of unit frequencies for the first-round word. A nonzero period would have to kill a primitive frequency, impossible. Thus even though the nullity exceeds half the matrix size, no two columns agree. This rules out a proof by duplicate columns on all composites.

At \(F_8\) the first word is nonconstant with a large rank deficiency, but the combined marks pair evenly with **every** first-round function because \(J\) is a square. The [second round](fermat-nim-counter.md#exactly-when-the-first-one-appears) separates them. This is why a null vector in (1) gives the decision without itself being a marked witness.

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_first_round_rank.py`. The [checker](../04-computation/experiments/fermat_first_round_rank.py) builds the chip counts directly, then computes the rank independently by taking the gcd of the binary word polynomial with \(X^P+1\). It checks every binary read on the first quotient at \(F_3,F_4\). For small composite tests of the rank identity it uses the auxiliary moduli \(17\cdot73,\ 17\cdot73^2,\ 17\cdot41\cdot89\), all with 2 a local square and 3 of negative Jacobi sign. These exercise the squarefree, repeated-factor and three-coordinate calculations. Only the first two moduli in the checker are Fermat numbers.
