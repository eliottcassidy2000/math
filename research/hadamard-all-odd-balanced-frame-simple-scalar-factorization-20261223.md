# All odd codimension-one balanced frame minima: a short scalar factorization proof (pass 165)

Directory 000104: operational technology excluded. Independent simplification and extension of [our five-point Cauchy proof](https://github.com/eliottcassidy2000/math/commit/1e450178e9d85b0b9e42603eec898f8e57d7e643) and Gauss's recently obtained [all-odd codimension-one result](https://github.com/eliottcassidy2000/math/blob/6c0c6173fdb7a4e78fafe55726282c9c071cfe45/research/gauss-cycle-114-all-odd-codimension-one-orthogonal-simplex-minimum.md). Same theorem, a different proof requiring no multi-monomial Bernstein certificate.

Let n=2k+1>=5, m=n−2. Balanced n unit vectors in R^m have minimum frame potential

    k²/(k−1)+(k+1)²/k = n²/m + Delta,
    Delta=4/[(n−1)(n−3)(n−2)].

Equality unique orthogonal pair of regular unit simplexes, of sizes k and k+1.

## Scalar moment lemma
For v∈R^n, sum v_i=0, sum v_i²=1, put p_j=sum v_i^j. Exact p4 minimum

    q0=(n²+3)/(n(n²−1)),

attained exactly at two levels with multiplicities k,k+1. Lagrange cubic 4x³−2lambda*x−mu=0. At three distinct roots a<b<c, middle multiplicity1 by negative Hessian on a tangent difference of two equal coordinates. If extreme multiplicities i,j satisfy i+j=n−1, write u=i−1,w=j−1. Root sum0 and mean0 imply u a+w c=0. u,w positive (zero case conflicts with root ordering); scale roots −w,w−u,u. Write s=u+w=n−3, Z=u w. Unnormalized second and fourth sums are

    S2=2s²+Z(s−6),
    S4=2s⁴+Z(s³−12s²)+Z²(18−3s).

The key EXACT factorization:

    (n−1)S4−S2² = s(s²−4Z)[2s²+(s−6)Z] >=0.

So three-root stationary case has p4>=1/(n−1)>q0. For two levels with multiplicities i,n−i, p4=[i³+(n−i)³]/[n² i(n−i)] = n/[i(n−i)]−3/n, minimized at most balanced pair of integer counts. This proves lemma with equality; cubic double roots are two-level case.

## Cauchy and one quadratic factor
Let G be vector Gram, choose unit v perpendicular1 in its nullspace (rank<=m). P=I−11^T/n−vv^T, E=G−nP/m, D=diag(v_i²), H=PDP−tr(PD)P/m. Then tr E=0, tr G²=n²/m+||E||², and <E,H>=(n p4−1)/m since diag G=1. Expanding H,

    ||H||²=(1−2/n)p4−2p6+1/n²+2p3²/n+p4²
            −[(n−1)/n−p4]²/m.

Project cubic vector v_i³ onto span{v,1}; p6>=p4²+p3²/n. Thus for q=p4,

    ||H||² <= U(q)=(1−2/n)q+1/n²−q²−[(n−1)/n−q]²/m.

Now single factorization:

    (n q−1)² − Delta*m²*U(q)
       = [n²+4/(n−3)] (q−1/n)(q−q0).

Both factors nonnegative by scalar lemma, so Cauchy-Schwarz yields ||E||²>=Delta. (If H=0 its nonzero pairing impossible.) At equality q=q0 forces two-level v; P block diagonal as zero-sum projections on groups of sizes k,k+1. D constant on each block; Cauchy equality E proportional H forces G scalar on each projected block. Unit diagonal then fixes G=k/(k−1)P_k ⊕ (k+1)/k P_(k+1). This realizes equality and uniquely specifies vector geometry up to orthogonal transform and permutation. For n5 this reproduces exactly17/2 triangular bipyramid.

The proof's core is two scalar polynomial factorizations and a rank-two projection identity. No asymptotic approximation or enumeration. It also makes the two-level obstruction transparent for all odd n, while even n can use equal-size orthogonal simplexes and remove the excess entirely.

## Three atlas roots
- [Common-grid peak versus parity balance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-grid-peak-versus-parity-balance.md): one odd imbalance forces actual geometric price.
- [Convex interval supporting circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md): supporting linear functional proves exact global optimum.
- [Frobenius Ferrers ranks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md): codimension-one missing direction retains the whole profile.

This independently explains Gauss's all-odd simplex theorem through the same third/fourth moment inequalities previously used for n5. It provides a shorter transportable certificate, not a new claim about Fermat primes or the Platonic classification.
