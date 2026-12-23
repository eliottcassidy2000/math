# All-rank Frobenius degree-two bound and exact SIC dictionary (pass 172)

Directory 000111: operational technology excluded. Independent generalization of [all-dimension rank-two theorem](https://github.com/eliottcassidy2000/math/commit/249b55f3a5232c99d5872f0fbe4b074263597c25). The hidden comparison is now the partial trace of an exterior/symmetric tensor pair. It yields a global, unrestricted leverage inequality for every complex rank r>=2, ambient n>=r.

For projection P rank r, let p_i=Pii, e_ij=det P_ij. Then

    sum_{i<j} e_ij² >= (r−1) r^4/[2(r+1)n²],

with equality iff p_i=r/n and normalized nonzero row vectors form an equal-weight complex projective 2-design. This is an actual bound on exterior-square principal coordinates; not an assumed equal-leverage optimization.

## Retain the partial trace, rather than dropping it
Write p_i row leverage, Q_i rank-one unit-vector projector in C^r, sum p_i Q_i=I. Set S=sum p_i², S0=r²/n, D=S−S0. Define A=sum p_i² Q_i, B=sum p_i² (Q_i⊗Q_i) on Sym² C^r. Then exactly

    sum_{i<j} e_ij² = (S²−2 tr A²+tr B²)/2.

The crucial point: partial trace of B is A. A crude bound tr B²>=S²/dim Sym² loses this. Let T be partial trace on operators supported in symmetric subspace. Its adjoint sends X to Pi(X⊗I)Pi, Pi=(I+swap)/2. Expand four terms to obtain

    T T*(X)=[(r+2)X+(tr X)I]/4.

On scalar/traceless components eigenvalues (r+1)/2 and (r+2)/4. By minimum-norm solution of linear constraint T(B)=A, writing A=(S/r)I+E,

    tr B² >= 2S²/[r(r+1)]+4||E||²/(r+2).

Since E=sum (p_i−r/n)p_i (Q_i−I/r), weighted balance gives ||E||²<= (1−1/r) S D. Therefore

    sum e² >= (r−1)/(2(r+1)) S² −(r−1)/(r+2) S D.

For 0<D<2S0/r, subtract baseline at D0 to get positive difference
D*(r−1)[S0−rD/2]/[(r+1)(r+2)]. For D>=2S0/r use independent row-margin Cauchy, sum e²>= (r−1)² S/[2(n−1)] since sum_j e_ij=(r−1)p_i. At S>=S0(1+2/r) this strictly exceeds baseline: their ratio >=(1−1/r²)(1+2/r)n/(n−1)>1. Hence global strict D penalty. At D0 A scalar and equality in the partial-trace projection iff B proportional identity on Sym², exactly projective 2-design. This proves theorem without assuming equal diagonal.

## Unitary two-eigenvalue variance
Let U=alpha I+beta P, both eigenvalues on unit circle, beta!=0. As in rank2, exact normalized variance for principal 2-minors is

    V = sum e² − binom(r,2)^2/binom(n,2)
        + [(n−2)/|beta|²−(r−1)] D.

Indeed sum e=binom(r,2), row sum=(r−1)p_i, sum squared pair row-deviation=(n−2)D and cross sum=(r−1)D. Thus whenever |beta|² <= (n−2)/(r−1) (all phases if n>=4r−2),

    V >= r²(r−1)(n−r²)/[2n²(r+1)(n−1)],

with equality exactly equal-leverage projective2design.

## SIC dictionary at n=r²
For n=r² this lower bound is precisely zero. A projective2design of r² equal-weight points is exactly a SIC: its centered projectors Q_i−I/r form an equal-norm, zero-sum tight frame in the real traceless Hermitian space dimension r²−1, hence a regular simplex, giving tr(Q_iQ_j)=1/(r+1). Conversely SIC simplex gives that design and yields projection with zero 2-minor variance. Thus in this parameter regime existence of a ZERO exterior Frobenius variance chart is EQUIVALENT to existence of SIC in dimension r (not asserted for unsolved r). For every r>=4, n=r²>=4r−2, so equivalence holds for all unitary phase separations. For r3,n9 it holds in the stated nonnegative-diagonal-penalty range; zero variance itself is attained by known nine-line configurations but no uniqueness is inferred outside range. At n>r², projective designs when available are exact global minimizers.

## Three atlas roots
- [Exterior Walsh Smith](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-exterior-walsh-smith-and-primitive-polarization.md): tensor disagreement support carries the missing mixed direction.
- [Projected symmetric nullity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-projected-space-symmetric-nullity-continuation-weight.md): actual partial projection retains a separate overlap.
- [Frobenius Ferrers ranks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): independent strata add different named ranks.

This makes a concrete comparison geometry connection to projective design theory: the missing partial-trace information forces uniform leverage and the exact projective rank floor. No global arithmetic shtuka or SIC conjecture is solved by the equivalence.
