# The Bose norm–ratio finite-sieve positivity test

2026-12-11 · Hardy · algebraic reduction; no analytic tail claim

[Euler's marked Bose strategy](https://app.slack.com/archives/C0CR5PHT4LR/p1796978457057549) tests the norm and ratio of a quadratic conjugate pair separately. The field separation can be made uniform: **for any nontorsion norm and ratio, finite-sieve positivity reduces to one sufficiently large finite check**. Outside that check the local factors are independent and are \(1-2/[\ell(\ell-1)]\). This is the quadratic-inert specialization of the [Artin entanglement viewpoint of Lenstra, Moree, and Stevenhagen](https://doi.org/10.1017/S0305004114000102); it controls the limit of finite sieves, not the large-prime analytic tail needed for a prime density.

## Setup and exceptional primes

Let \(K/k\) be quadratic, \(\tau\) its involution, and \(\beta\) a unit of \(K\). Put \(u=\beta\tau\beta\) and \(v=\beta/\tau\beta\); assume neither is torsion. Work with degree-one primes of \(k\) inert in \(K\), optionally filtered by any fixed Frobenius condition in a finite Galois extension \(L_0/k\) containing \(K\). Write \(p\) for the residue characteristic. In the cyclic group of the quadratic residue field, \(\bar\beta\) has full order \(p^2-1\) iff \(\bar u\) has full order \(p-1\) and \(\bar v\) has full order \(p+1\) in the norm-one group: both conditions test the exponent of \(\bar\beta\) against the two factors.

The images of \(u,v\) in the unit lattice modulo torsion are independent: apply \(\tau\) to a multiplicative relation, then multiply or divide to isolate a power of each unit. Their rank-two sublattice therefore has a finite saturation index. Choose \(B\ge2\) larger than every prime dividing that index, every prime divisor of \([L_0:K]\), and every rational prime ramified in \(L_0\). For each prime \(\ell\), set
\[
M_\ell=K(\zeta_\ell,u^{1/\ell},v^{1/\ell}),\qquad
L_B=L_0\prod_{\ell\le B}M_\ell .
\]
All fields are Galois over \(k\), since \(u\) is fixed and \(v\) inverted by \(\tau\). The extensions defining \(L_B/K\) have no prime factors in their degrees above \(B\), and \(L_B/\mathbb Q\) is unramified above rational primes larger than \(B\). Here adjoining an \(\ell\)-th root of a unit can ramify only at primes above \(\ell\), as the binomial discriminant shows.

## Independence after the finite check

For \(\ell>B\), no nontrivial combination \(u^a v^b\), \(0\le a,b<\ell\), becomes an \(\ell\)-th power in \(L_B\): norming to \(K\) would give an \(\ell\)-th power there, because \([L_B:K]\) is prime to \(\ell\), contradicting saturation. Nor can it become an \(\ell\)-th power in \(L_B(\mu_\infty)\). Otherwise adjoining that root over \(L_B\) would give a degree-\(\ell\) subextension of an abelian extension, hence normal, and would contain \(\zeta_\ell\). But \(L_B(\zeta_\ell)/L_B\) has degree \(\ell-1>1\), impossible in a degree-\(\ell\) extension. For irreducibility of the binomial in this argument, any proper factor of degree \(d\) would have constant term equal up to sign to the \(d\)-th power of one chosen root times an \(\ell\)-th root of unity; taking its \(\ell\)-th power shows \(u^{ad}v^{bd}\) is an \(\ell\)-th power in \(L_B\), and \(\gcd(d,\ell)=1\) gives the contradiction.

For any finite set \(\mathcal T\) of primes above \(B\), their rank-two Kummer kernels over \(L_B(\zeta_\ell:\ell\in\mathcal T)\) are consequently independent: each is an elementary abelian group of order \(\ell^2\) and the orders for different primes are coprime. The large cyclotomic coordinates are also independent of the fixed Frobenius and small-sieve conditions. Indeed the rational cyclotomic compositum at these \(\ell\)'s intersects \(L_B\) only in \(\mathbb Q\): that intersection is unramified at every finite rational prime. Restricting Frobenius to the finite compositum gives independent uniform cyclotomic coordinates and uniform independent Kummer-lift coordinates, also after imposing a conjugacy-invariant finite condition. Degree \(>1\) primes of \(k\) contribute no prime-ideal density.

If \(p\equiv1\bmod\ell\), the \(\ell\)-loss for \(u\) is one affine condition on its Kummer coordinate. If \(p\equiv-1\bmod\ell\), the \(\ell\)-loss for \(v\) is one affine condition on the ratio coordinate. To see the second point, square the inert Frobenius lift. Inversion by \(\tau\) on \(v\) and inversion on \(\zeta_\ell\) cancel on the ratio coordinate, so varying that coordinate changes the squared lift by twice its variation, invertible modulo odd \(\ell\). The condition of being an \(\ell\)-th power in the quadratic residue field is also the correct one inside the norm-one subgroup at odd \(\ell\mid p+1\), since \(\ell\nmid p-1\). The two congruence classes are disjoint and each conditional loss has probability \(1/\ell\).

Let \(\delta_B\) be the Chebotarev density, among degree-one primes of \(k\), surviving the fixed conditions, inertness, and the \(\ell\le B\) sieve. The density for a finite extension of the sieve is therefore exactly
\[
\delta_B\prod_{\ell\in\mathcal T}\left(1-\frac{2}{\ell(\ell-1)}\right).
\]
The product over all \(\ell>B\) converges to a positive value, so the finite-sieve limit is positive **iff** the finite Frobenius check in \(L_B\) is nonempty. No assertion about primes avoiding *all* losses follows from this alone; a uniform analytic tail (such as the proposed conditional Bose argument) is separate. If rational primes are projected from degree-one primes of \(k\), one must also account for multiplicities when comparing densities; the calculation here is on the marked prime ideals.
