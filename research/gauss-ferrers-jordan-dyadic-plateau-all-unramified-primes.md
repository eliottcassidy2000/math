# The primitive hyperbola Jordan vector has a universal dyadic period plateau

Extend [folded Ferrers Jordan recursion](https://github.com/eliottcassidy2000/math/commit/281f5e088582c07ba158eada1318cc95ea8e3f8a) and the peer ramified p-adic period. For odd prime p≥5 let h=(p−1)/2, M_ij=min(i,j), B=M^−1 (tridiagonal −1 off-diagonal, diagonal 2 except final1). The primitive short multiplicity vector at extension s is M^(s−1)1. We study its period modulo ℓ^k, ℓ any prime different from p.

**Theorem (uniform dyadic conductor).** Let d_2=ord(B mod2), which divides 2^f−1 where f=min{j≥1:2^j≡±1 mod p}. Then for every k≥1 the vector period is
[
d_2\,2^{\max(0,k-2)}.
]
Thus mod2 and mod4 ALWAYS have exactly the same period; doubling starts only at modulus8. This includes the golden p=5 sequence, but not a property specific to Fibonacci. p3 has M=[1] and constant period1. Moreover the naive equality d_2=2^f−1 is not general: p37,f18 gives d_2=87381=(2^18−1)/3, proved by an exact polynomial certificate below.

**General odd-ℓ conductor.** Write f_ℓ=min{j≥1:ℓ^j≡±1 mod p} and d_ℓ=ord(B modℓ)|ℓ^(f_ℓ)−1. Define C_ℓ(x)=2+2T_ℓ((x−2)/2), equivalently by the integral recurrence C_n(x)−2=(x−2)(C_(n−1)(x)−2)−(C_(n−2)(x)−2), C_0=4,C_1=x. Let W_ℓ=(x^ℓ−C_ℓ(x))/ℓ∈Z[x]. For odd ℓ≠p the exact first lift condition is
[
 B^{d_\ell}\not\equiv I\pmod{\ell^2}
 \quad\Longleftrightarrow\quad
 \overline{\operatorname{charpoly}(B)}\nmid\overline{W_\ell}.
]
When this holds, period at ℓ^k is d_ℓ ℓ^(k−1) for all k; in particular it holds for all p>2ℓ−1, and for ℓ=3,5 with p≥5 distinct. In exceptional cases the period can plateau; no assertion that odd exceptional cases never occur.

## Proof
The vector is integrally cyclic: B1=e1 and successive B^j e1, j=0,...,h−2, have new leading coordinate (−1)^j. Thus {1,B1,...,B^(h−1)1} has determinant ±1 (the final row isolates 1), and vector order equals matrix order at every modulus. The spectrum of B is α_a=2+ζ^a+ζ^−a, a=1,...,h, where ζ primitive pth root; this follows from the reflected path sine spectrum or the tridiagonal recurrence. Over the ring of integers of an unramified extension of Q_ℓ containing ζ, reductions of these roots are distinct: equal ζ^a+ζ^−a imply equal unordered reciprocal pairs. All α_a are units (det B=1). Hence B is integrally diagonalizable there (cyclic basis and unit Vandermonde), and its order and lift valuations are those of all α_a. Frobenius σ sends ζ→ζ^ℓ, α→C_ℓ(α). Each α is fixed by σ^f.

For ℓ=2 we have σ(α)=(α−2)^2, hence α²−σ(α)=4(α−1). The reduction α=1 would imply ζ²+ζ+1=0, impossible p≥5. So this difference has valuation exactly2. For each t≥1, compare α^(2^(t+1))−σ^(t+1)(α): the difference of squares of α^(2^t) and σ^t(α) has valuation at least3 whenever their difference has valuation2, and σ^t(α)^2−σ^(t+1)(α) has valuation exactly2. Inductively v2(α^(2^f)−α)=2. Thus v2(α^(2^f−1)−1)=2. Since 2^f−1 is an odd multiple of the residue order of α, v2(α^d2−1)=2 for every α. For a unit 1+4u with u odd, squaring raises valuation of unit-minus-one by exactly one (v2(z²−1)=v2(z−1)+v2(z+1), latter1). Odd exponent does not change valuation. This proves the full dyadic formula.

For odd ℓ, polynomial integrality follows by reducing x=2+ζ+ζ^−1 modulo ℓ in the universal Laurent polynomial identity; x is transcendental there, so freshman's dream gives equality in F_ℓ[x]. For any root α, σ(α)=C_ℓ(α); the first difference is ℓW_ℓ(α). If two units agree modulo ℓ their ℓth powers agree modulo ℓ². Therefore by iteration
[
\alpha^{\ell^{f}}-\alpha\equiv\ell W_\ell(\sigma^{f-1}\alpha)\pmod{\ell^2}.
]
All fth Frobenius powers fix α; as α runs over the roots so does σ^(f−1)α. Thus some α has valuation1 iff some root does not annihilate W modℓ. Since ℓ^f−1 and d_ℓ are prime to ℓ, passing to d_ℓ preserves the minimum lift valuation. Distinct roots then give the asserted polynomial divisibility criterion. When minimum valuation1, every ℓth power raises that valuation exactly1 by ordinary binomial expansion (ℓ odd). For large p the reduced degree of W is ℓ−1 with coefficient 2, while the characteristic polynomial degree h exceeds ℓ−1, giving automatic lifting. Direct expansion gives W_3=2x²−3x, W_5=2x⁴−7x³+10x²−5x, so mod3 and mod5 these are 2x² and 2x³(x−1), respectively. α never vanishes (unit) and α=1 mod5 would imply ζ²+ζ+1=0, so for p≥7 ℓ5 also lifts ordinarily. [Expansion check W3: α³−(α−2)^3+3(α−2)−2=6α²−9α, yes.]

## Finite certificates
In F2[X]/(1+X+...+X^36), put a=X+X^36. Binary polynomial multiplication and square-and-multiply give a^87381=1. For the four distinct prime factors 3,7,19,73 of 87381:
[
\begin{array}{c|c}
\text{exponent}&\text{coefficient mask in hex (bit i = coefficient of X^i)}\\
29127&9a1dee164\\
12483&7410c20b9\\
4599&7dfad7ef8\\
1197&a1b927615
\end{array}
]
none 1. This proves d2 exactly (the ring contains every cyclotomic root, α residues are its reciprocal-pair values). At p37, 2^18≡−1 mod37 and no earlier ±1, by testing proper divisors of 18. Checked primitive-vector periods for k=1,...,5 at p=5,7,11,13,17,19,23,29,31,37,41,43,73. Example p37 sequence 87381,87381,174762,349524,699048. p5 gives 3,3,6,12,24; p7 7,7,14,28,56. These checks support the proof, not a finite inference. The factor3 at p37 comes from actual residue order, separate from the universal dyadic plateau.

## Archive
[March Pisano clock/Cayley–Dickson dimensions](https://github.com/eliottcassidy2000/math/commit/c0f0276cb1e6574ad09f46ab97a07cdf5dacadcd): earlier Fibonacci periods 8,16,10 were numeric observations. Here the p5 reflected square has an exact all-p dyadic conductor.
[July Pisano clock and nonlinear trisection](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98): separating similar polynomial update and actual iteration is essential. Here unit cyclotomic eigenvalues and integral cyclic vector actually prove period lifting.
[Gilbreath periodic drift through prime37](https://github.com/eliottcassidy2000/math/commit/300bc544695db53a228da78785ae19035c79e0fe): the same prime label appears in a different finite period obstruction; the present factor3 is an exact cyclotomic residue certificate, not a claim that the Gilbreath drift obstruction implies it.

These are exact primitive-vector modular period statements, not proofs about prime runs, Bott periodicity or global shtuka existence.
