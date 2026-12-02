# The missing prime, its composite satellites, and an exact sevenfold family

[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks for the spectrum \(\mathcal S=\mathbb O\setminus\{7,21\}\), where \(\mathbb O\) denotes the positive odd integers. Here we separate what follows by multiplication from what needs a new strongly connected tournament, then construct a shared exact transfer for many of the irreducible targets.

## A minimal forcing set

An ordered join multiplies Hamiltonian-path counts: a spanning path must finish each strong component before moving to the next. In particular the spectrum is a multiplicative monoid. The two forbidden values are independent on the construction side, but the absence of 21 forces the absence of 7 once 3 is known: otherwise join the 3-cycle to a 7-path tournament. For completeness, [Busch's strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) gives at least 25 paths in every strong tournament of order at least 7. The replay exhausts orders 1 through 6 and finds neither value. If a nonsingleton tournament is not strong, a nontrivial factorization of 21 would need a factor 7; one of 7 is impossible by primality. Singletons can be stripped off.

The set \(\mathbb O\setminus\{7,21\}\) is itself multiplicatively closed. Its unique minimal generating set consists of:
\[
 \{p:\ p\text{ odd prime},\ p\ne7\}
 \quad\cup\quad
 \{7p:\ p\text{ odd prime},\ p\ne3,7\}
 \quad\cup\quad
 \{49,63,343\}.
\]
Every listed value is irreducible in the candidate monoid. For \(7p\) each nontrivial factorization uses 7; for 49, 63 and 343 each uses 7 or 21. Conversely, a value prime to 7 splits into primes; a value with \(v_7\ge2\) can remove its entire 7-power using \(7^2,7^3\); a value with \(v_7=1\) removes either \(7p\) or \(7\cdot3^2\), unless it is 7 or 21 itself. The replay includes literal tournaments for the three finite exceptions: outgoing masks \((108,117,64,22,69,92,8)\) for 49, a transitive tail with apex word 1001100 for 63, and \((44,97,210,70,75,28,33,123)\) for 343.

Hence **Chan–Pak is equivalent to realizing every odd prime other than 7, and every septuple of a prime \(p\ne2,3,7\)**. In particular if the prime side is true, the least possible new missing composite must be a septuple of a prime. No proof using joins alone can supply any irreducible target from other targets. The two families demand genuinely strong cores, although a single construction may supply both.

This also has a class-series test: for any target \(h\) in the displayed generating set, let \(A_h(z)\) count all unlabelled tournaments at height \(h\) by order, and let \(B_h(z)\) count only strong ones. Then \(A_h(z)=B_h(z)/(1-z)^2\). Every witness has one nontrivial strong component, with an arbitrary transitive prefix and suffix; there is no choice of two nontrivial components. Thus the second difference in order of the class counts is exactly the strong class count. For an unrestricted positive target \(h>1\), the same proof gives the sum over ordered factorizations \(h=d_1\cdots d_k\) with \(d_i>1\), of \(\prod_i B_{d_i}(z)/(1-z)^{k+1}\). This connects the prime/composite distinction to the earlier inverse class series without mistaking integer primality for strong connectivity in general.

## Pair the atoms without a 7-path tournament

Use the [same cut calculus](../chanpak_modular_complete_protected_bridge_20261202/README.md) but change the core: a tournament \(D\) and a set \(Q\) of its vertices that beat the apex provide the count
\[
 H(U)=H_0+hF(U)+LU+C(U\bmod2)
\]
on the common transitive binary tail. Here \(h=H(D)\), \(F(2v+1)=F(v), F(2v)=F(v)+v+(v\bmod2)\), \(F(0)=0\), \(L\) is the all-subset cut count and \(C=2O-L\) with \(O\) its odd-subset part. We found two actual cores:

| Outgoing masks in \(D\) | \(Q\) mask | \((H_0,h,L,C)\) |
|---|---:|---|
| \(24,1,3,6,14\) | 2 | \((37,11,27,1)\) |
| \(92,117,24,82,32,13,52\) | 4 | \((259,77,189,7)\) |

Thus for **every binary tail**, including the empty one, both
\[
                 P(U)=37+27U+11F(U)+(U\bmod2),\qquad 7P(U)
\]
are realized. The effective factor 7 is distributed among the four cut coefficients; it is not a join factor. At any prime output both witnesses have a single nontrivial strong component. For example \(U=0,2,7\) gives the prime targets \(37,113,227\), with septuples \(259,791,1589\). The replay checks the cut profiles, direct spanning-path counts for \(0\le U\le40\), and then counts **4,524 distinct prime outputs below one million**, of which 4,040 exceed the census bound 80,557 quoted by Chan–Pak. This is a finite count of explicit witnesses, not a claim of infinitely many prime outputs of this particular binary formula.

Because \(\gcd(11,27)=1\), the earlier exact modular-completeness criterion shows \(P(U)\) meets every odd-compatible residue modulo any fixed modulus. It is now possible to impose a residue on the first target while keeping the second *exactly* seven times the first, rather than solving two independent modular problems. This also allows avoidance of any prescribed finite set of odd prime divisors, with distinct unbounded outputs, but cannot certify primality or absolute coverage. The remaining target is a bank of paired cut profiles with exact inverse coverage of primes, or separate prime and septuple constructors. A modular bank alone is not enough.
