# Unramified normal phases recover the full divided-power jet lattice

This extends [Gauss's sharp one-matrix cutoff through p² jets](https://github.com/eliottcassidy2000/math/blob/4d6cef602635312fbf490f38182d25d1c913cdc7/research/gauss-bsd-nondiagonal-jet-single-test-sharp-through-p-squared.md) and [Parmenides's logarithmic window](https://github.com/eliottcassidy2000/abstract-structures/blob/3af2a63c5c360bf7b0972a3e51f2fb01a5158ce9/abstract-concepts/bsd-nondiagonal-jet-log-period-window.md). It is an ordinary arbitrary-lattice theorem, not an identification of the mixed BSD comparison.

Let X be a nilpotent integral endomorphism of a full lattice Lambda over Z_p, X^t=0, t>=2. Write d=floor(log_p(t-1)). Let K_f/Q_p be the unramified extension of degree f>=d (f>=1), with ring O_f, and base-change the lattice. Set
    Y_j=X^(p^j)/p^v_p((p^j)!)   (1<=j<=d).
The following are equivalent:
1. Every divided power X^n/n! preserves Lambda.
2. Each Y_j preserves Lambda.
3. The d matrices exp(alpha_i X) preserve the base-changed lattice, where alpha_i in O_f have residues linearly independent over F_p.
In particular **one** normal phase alpha in O_d suffices on a base-changed original Z_p-lattice: choose its residue with Frobenius conjugates a normal basis, and test only exp(alpha X). Galois conjugation gives the other d tests automatically. For d=0 integrality is automatic. These exponentials have determinant one, so preservation is equality rather than an extra cokernel condition.

This is a sharp unramified degree threshold. For every f>=1 and t>=p^(f+1)+1, there is a full Z_p-lattice on the regular rational t-jet algebra such that exp(alpha X) preserves its base change for EVERY alpha in O_f but Y_1 does not preserve it. Thus no phase bank all in extension degree f can detect full divided-power stability beyond p^(f+1) jets. Over arbitrary O_f-lattices (not necessarily descending), d phase readouts are also optimal in number: fewer cannot certify stability universally.

## Proof: digit coordinates and a Moore Jacobian

Write n<t in base p as n=sum_j n_j p^j. Legendre gives
    v_p(n!)=sum_j n_j v_p((p^j)!).
Hence X^n/n! is a unit times X^(n_0) times product_j Y_j^(n_j). This proves equivalence 1 and 2, and their implication to 3.

For the reverse, subtract the known integral polynomial of degrees 0,...,p-1 from exp(alpha_i X). Express the residual Z_i using the displayed base-p monomials as a polynomial in (Y_1,...,Y_d) over R=O_f[X], with zero constant term. Its Jacobian in Y at zero, reduced modulo (p,X), has entries alpha_i^(p^j) times a fixed unit for each column. This Moore matrix is invertible: a dependence would give a nonzero linearized polynomial vanishing on the F_p-span of d independent residues, with p^d elements; taking a p-th root of coefficients in the perfect residue field reduces its degree to at most p^(d-1), impossible. Thus the Jacobian is invertible over the local coefficient ring (X is nilpotent). A multivariate formal inverse exists by solving each homogeneous degree recursively, using that same inverse Jacobian. Evaluate it at the commuting nilpotent matrices Z_i: every term of sufficiently high total degree vanishes since each Z_i has positive X-order. This gives each Y_j as an integral polynomial in the Z_i over R. Faithful flatness of unramified scalar extension descends integral preservation to Lambda.

For a normal residue in F_(p^d), the normal-basis theorem gives its d Frobenius conjugates as an independent bank. The source Lambda and X descend to Z_p, so if one exp(alpha X) is integral, all conjugates are integral. No ordinary scalar check on a single F_p residue has this larger bank.

## Sharp degree counterexample

Put N=p^(f+1), M=p^f-1, and work first at t=N+1. In Q_p[X]/X^t define the rational polynomials
    Z_r=sum_(p<=n<t, n=r mod M) X^n/n!   (r mod M).
Let Lambda be the subring Z_p[X,Z_0,...,Z_(M-1)], regarded as a full lattice. It is finitely generated as a module by monomials in nilpotent generators, and contains the ordinary polynomial lattice. It is stable under X. For every Teichmüller unit zeta in O_f, exp(zeta X) is a known integral low-degree polynomial plus sum_r zeta^r Z_r. The extension lattice is therefore preserved. All alpha in O_f follow: alpha congruent to zeta mod p gives exp(alpha X)=exp(zeta X) exp(p beta X), and exp(p beta X) is integral by v_p(n!)<=n-1; the zero residue case needs only the latter factor.

But Y_1=X^p/p is not in Lambda. In any integral polynomial expression of Y_1 in the generators, comparison at degree p forces a unit coefficient on the bare generator Z_(p mod M). The other terms contributing at that degree are ordinary integral polynomials. At degree N, p^(f+1)≡p mod M, so that same bare generator contributes coefficient 1/N!, of valuation -v_p(N!). Every other positive-degree product contributes only coefficients with strictly greater valuation at degree N: for a proper decomposition of a pure prime power into smaller positive indices there is at least one base-p carry, so sum_i v_p(n_i!)<v_p(N!). Multiplying by a positive power of X also cannot attain the valuation -v_p(N!), since the coefficient index is then <N. Another bare Z_r cannot contribute at degree N. Thus the forced unit term cannot cancel, contradicting that Y_1 has zero coefficient there. Since 1 lies in Lambda, Y_1 cannot be integral on it. For larger t use the identical construction at that truncation and project to t=N+1.

## Sharp number of phase readouts, even at fixed width

Over O_f use the full divided-power algebra D with basis D_n=X^n/n!, 0<=n<t; its multiplication D_i D_j=binom(i+j,i) D_(i+j) is integral. The augmentation indecomposables modulo p (positive-degree ideal modulo its square and p) have one basis vector in each degree p^j<t: at a pure prime-power degree all products of smaller positive terms vanish by the carry, while every other degree is a product without a carry (split off a nonzero base-p digit). Thus this space has dimension d+1, including X. The subring generated by X and fewer than d exponential phase polynomials can span at most one plus the number of polynomials in these indecomposables. It is a full O_f-lattice preserved by the chosen phases and X, yet cannot contain all the Y_j. This is the lower bound in number for arbitrary O_f-lattices. It does not contradict the single normal-phase test for descended Z_p-lattices, which automatically supplies f conjugate readouts.

## The prime-typical threshold

For f=1 the theorem recovers Gauss's exact two-way one-matrix result through p² jets. At width p²+1 use any normal phase in the unramified quadratic extension. For width p³+1 degree three is necessary to guarantee all divided powers, and so on. The phase-count is logarithmic in the width, not the length of its full Teichmüller orbit. In particular the additional factorial digits at p^2,p^3,... are the exact new independent directions. This creates a concrete use for Frobenius normal transport: the conjugation mark recovers all missing digits from one extension-valued comparison, rather than asserting that an ordinary clock already preserved every needed operator.

Three archive links: [normal-basis invariant Frobenius cycles](https://github.com/eliottcassidy2000/math/commit/792fb092b7eff2dccfbc69afd1bd6fccd23f5641), [normal-basis carousel fibres and complement lines](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc), and [Witt long-jet prime-19 collision](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/project11_long_jet_first_product_collision_two_repairs_prime19.md). The first two supply the named conjugate-bank perspective and the last illustrates a genuine omitted coefficient. Here all three become a finite nilpotent calculation; no transfer from the Witt construction or proof of BSD rank equality is asserted.
