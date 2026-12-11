# Higher integral seams of Fourier blocks: exact Smith factors

The [five-cycle from Drinfeld twist](riemann_external_drinfeld_marked_duality_top_jump_five_cycle_20261211.md) has two golden Fourier blocks over Q_5(sqrt(5)), glued along F_5[Y]/Y². The same mechanism gives a full Smith law for any number of blocks at prime conductor. It also computes the completely split wild conductor tower. This concerns **the factorization of one fixed primitive-conductor polynomial after a base change**, not the CRT across different conductor factors of X^n−1; the latter has its own exact treatment in [Mahatab–Sampath](https://arxiv.org/abs/1401.7696).

## Prime conductor: d intermediate Fourier blocks

Let E=Q_p(zeta_p), and let K be the unique intermediate field of degree d over Q_p (d divides p−1). Write m=(p−1)/d and let pi be any uniformizer of O_K. The Galois orbits of the primitive roots over K give d monic factors f_0,...,f_(d−1) of Phi_p(1+Y), each of degree m; each branch R_i=O_K[Y]/f_i is the integer ring O_E (with its chosen root). The map to the normalization

    R = O_K[Y]/Phi_p(1+Y)  ->  product_(i=0)^(d−1) R_i

has Smith exponents **0,1,...,d−1, each repeated m times**, with respect to pi. In particular its index is p^(m d(d−1)/2).

Indeed for any two distinct primitive roots, their differences have valuation 1/m in the normalization v_K(pi)=1. Thus f_j evaluated in branch i!=j, a product of m such differences, is pi times a unit. Take as a source basis

    Y^r prod_(i<j) f_i(Y),     0<=j<d, 0<=r<m.

Its elements are monic of the successive degrees jm+r. In the CRT matrix each block column j is zero above its diagonal, divisible everywhere by pi^j, and on the diagonal becomes multiplication by a unit after dividing by pi^j. The divided matrix is therefore invertible over O_K, yielding exactly the claimed diagonal factors. The conductor ideal into the product is (pi^(d−1)) componentwise: a polynomial supported only on one branch is divisible by every other monic factor, whose evaluations produce that ideal, and all remaining branch coefficients can be chosen.

Every *pair* of branches glues modulo pi, on the same ring F_p[Y]/Y^m. But requiring those pairwise congruences alone imposes only m(d−1) residue digits, whereas true simultaneous gluing imposes m d(d−1)/2. The missing higher conditions can be written without choosing any abstract Smith basis. Interpolate the branches in their stated order. After interpolating the first j branches by P, the next residual (value−P) in R_j must be divisible by pi^j. If so divide by the evaluated product of the first j factors and add its unique degree-<m correction times that product. This staircase is the exact higher seam. For p=5,d=2 this recovers the dual-number seam and index 25. For p=7,d=3 the exponents are 0,0,1,1,2,2 and pairwise congruence misses two residue digits.

## Completely split wild conductor p^a

Now instead take K=Q_p(zeta_(p^a)), the full splitting field, let pi=zeta−1, and evaluate on all primitive roots. The Smith exponents of

    O_K[X]/Phi_(p^a)(X) -> product over primitive roots of O_K

in ascending order, indexed j=0,...,phi(p^a)−1, are explicitly

    d_j = j + sum_(1<=r<a) phi(p^r) floor(j/phi(p^r)).

This is a Newton or [Bhargava P-ordering](https://doi.org/10.1090/S0894-0347-09-00638-9) calculation with the ordering specified explicitly. List the root exponents u_j in increasing positive order, skipping multiples of p, and put alpha_j=zeta^(u_j). For distinct root exponents the valuation in units of pi is p^v where v=v_p(u_i−u_j). Write p^v=1+sum_(1<=r<=v) phi(p^r). At each depth r, the ascending reduced residues cycle modulo p^r in blocks of length phi(p^r). Among the first j roots the class of u_j occurs exactly floor(j/phi(p^r)) times, the least possible multiplicity. Every still unused root has at least that many earlier neighbors in its own class at each depth. Therefore the valuation of prod_(i<j)(alpha_j−alpha_i) is d_j and no later root gives a smaller valuation. The Newton evaluation matrix is lower triangular with column j divisible by pi^d_j and unit diagonal after division; this proves the Smith formula, not only the determinant.

For a=1 the exponents are 0,1,...,p−2, and at p=3,a=2 they are (0,1,4,5,8,9). The conductor exponent at each root is the final d_j: a polynomial supported on one root must contain all other linear factors, and their evaluation valuation is independent of the root by Galois symmetry. The ascending greedy inequalities and diagonal sums were checked in 22 cases with p in {2,3,5,7,11} and p^a<=800. For the full polynomial X^(p^a)−1 in the splitting field, order *all* exponents 0,1,...,p^a−1 instead. The same argument replaces phi(p^r) in the denominator of the floor by p^r, giving j+sum_(1<=r<a) phi(p^r) floor(j/p^r). Its final conductor exponent is a phi(p^a), also the valuation of the derivative at any root. No claim is made here for arbitrary partially split wild blocks; unequal fractional branch valuations mean the prime-conductor block argument cannot simply be copied.

The exact mark to retain is the evaluation lattice plus these successive congruences. The rational Fourier decomposition alone forgets every one of the positive exponents. This gives a concrete local comparison model for the ongoing gluing program, not an object over Spec Z.
