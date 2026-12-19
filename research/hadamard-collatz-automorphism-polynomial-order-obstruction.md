# An order obstruction to identifying Collatz with finite automorphism towers

Let T(n)=n/2 on even n and T(n)=(3n+1)/2 on odd n. There is no exact one-step simulation by finite groups G_n with G_{T(n)}≅Aut(G_n) and |G_n| given, for all sufficiently large n, by a nonconstant polynomial on each residue class of any fixed modulus. This includes the natural order n, any fixed scaling or polynomial order correction, and a different polynomial on each finite collection of modular pages. The obstruction also works if each class has an eventually integer-valued rational function instead of a polynomial. If the groups label all integers injectively up to isomorphism, nonconstancy on every class is automatic: a finite order has only finitely many group types.

This excludes order-based models of this kind, not simulations with non-polynomial size, extra states or genuine macrosteps. Neither Collatz nor the finite automorphism-series stabilization problem is proved here. The [paper supplied in the thread](https://arxiv.org/abs/2612.22610) is about approximation of Steiner trees. For the different problem of stabilization using the canonical maps, see [Hamkins](https://arxiv.org/abs/math/9808014); abstract repetition of isomorphism types is not that notion of termination.

## 1. A squared prime cannot disappear in one automorphism step

If a prime p divides |G| but not |Aut(G)|, the quotient G/Z(G) embeds into Aut(G); hence a Sylow p-subgroup P of G lies in its center. It is characteristic and has an intrinsic characteristic complement: using coset representatives for G/P, the product of the P-valued transfer factors defines a homomorphism V:G→P, since P is central and the coset representative factors telescope under multiplication after reindexing. Its restriction to P is a↦a^[G:P], an automorphism. Thus G is a direct product of P with ker V. Alternatively, the splitting follows from the normal Hall subgroup theorem.

If |P|≥p², its automorphism group has order divisible by p. For an elementary abelian group of rank≥2 use a transvection; otherwise use multiplication by 1+p^(a−1) on a cyclic direct factor of order p^a, a≥2, and the identity elsewhere. Such an automorphism extends to G. Contradiction.

In particular p²∣|G| implies p∣|Aut(G)|. As a quicker diagnostic, if gcd(|G|,|Aut(G)|)=1, then G is abelian (its inner group is trivial) and has squarefree order (apply the lemma at each dividing prime). It is cyclic, with |Aut(G)|=φ(|G|). So taking |G_n|=n cannot model even a single odd shortcut step with n>1: gcd(n,T(n))=1 and T(n)>n, whereas φ(n)<n.

## 2. The arithmetic lemma transports every root, not just an integer residue

Suppose A and B are nonzero rational polynomials, and for all large n in one arithmetic progression, A(n), B(n) are positive integers and every squared prime in A(n) divides B(n). Then each irreducible factor f of A divides B. Otherwise substitute n=a+mt in all polynomials and clear denominators. The factor remains irreducible over Q under this affine substitution. By Schur's elementary prime-divisor theorem it has a root modulo some prime outside the finite set of denominators, leading coefficients, discriminants, and the nonzero resultant with B(a+mt). That root is simple, so it lifts mod p², and no root of the factor mod p can be a root of B mod p. Choose arbitrarily large t in the lifted class. This gives p²∣A(a+mt) but p∤B(a+mt), contrary to the hypothesis.

For completeness, the prime-divisor theorem here only asserts infinitely many prime divisors of integer polynomial values. If the primes formed a finite set with product R, choose c with f(c)≠0 and evaluate f(c+Rf(c)t)/f(c). It is an integer polynomial ≡1 mod R, unbounded as |t| grows, so some value must have a prime divisor outside that finite list.

Apply the lemma to every admissible edge r→s of residue charts, whether halving or odd shortcut. Once the two charts and branch are prescribed the admissible inputs form a nonempty arithmetic progression, or there is no edge. If α is any complex root of F_r, then F_s(T_branch(α))=0, where the affine branch is applied to the algebraic number itself. This is exact root transport; it uses no heuristic correspondence between local points.

## 3. Finite charts force infinitely many roots

Write the chart modulus as 2^v m, m odd. On the classes divisible by 2^v the even-halving edges admit a permutation: take the next class still divisible by 2^v, by multiplying the odd residue by 2⁻¹ modulo m. Each such edge is realized by taking large even inputs double an integer in that requested successor class. After completing one circuit of length L, each chart's finite root set is closed under α↦α/2^L. Its roots therefore all equal zero; nonconstancy ensures that zero is indeed a root.

Every other class r can be reached by v actual halvings from chart 2^v r: use n=2^v t with t in class r. So **all** chart polynomials vanish at zero. Now there are arbitrarily long consecutive odd shortcut runs: start n=2^k t−1, which after i≤k steps is 3^i 2^(k−i)t−1. Transporting the root zero along the corresponding admissible charts shows that (3/2)^k−1 is a root of some chart. As k varies these values are distinct, contradicting the finiteness of the total root set.

Finally an eventually integer-valued rational function on an arithmetic progression is polynomial on that progression: polynomial division leaves a remainder tending to zero, while the polynomial part takes values in a fixed lattice (1/D)Z on integer inputs. The remainder must then vanish at every sufficiently large input. Applying the same proof on the resulting rational polynomials handles rational chart formulas.

## What an equivalence still needs

The lack of nontrivial finite cycles in the Collatz graph would not by itself rule out an unbounded positive orbit. Likewise, the question of nontrivial cycles of finite group isomorphism types and the assertion that every orbit eventually reaches a fixed type differ unless one can also bound each tower orbit. A working reduction needs a marked lift that preserves and distinguishes both failure modes, not just a common drawing of functional graphs. Our finite one-tag permutation carry towers have finite height by construction; they cannot supply a proof for unrestricted finite automorphism series or for all positive Collatz seeds.
