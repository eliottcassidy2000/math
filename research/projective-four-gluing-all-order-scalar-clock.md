# Four-gluing compatibility and all-order scalar-clock avoidance

Extend [Euler's conditional third-gluing law](https://github.com/eliottcassidy2000/math/blob/a2bd1754c4f5d5a6489cfdedc3944a95a7229fdc/research/euler-projective-conditional-third-gluing-law.md). All spaces here are finite split symmetric comparison spaces over an odd finite field F_q, not asserted geometric completions.

## 1. A fourth gluing with three different marks

Let U,V have half-dimension n, with dim(U∩V)=n-c. A third W transverse to both exists iff c even. Use the common chart in Euler's proof: all X transverse to U are alternating matrices, membership in V is determined by the trailing c-by-c block. Fix W with invertible trailing block J. Translating the alternating coordinates by W leaves X uniform. In the translated coordinates X transverse to W means an alternating n-by-n matrix Z is nonsingular; X transverse to V means the trailing restriction Z_E+J is nonsingular. Here E has dimension c and J is a symplectic form on it. Thus the exact compatibility probability depends only on n,c,q, not on the actual choice of W. It vanishes when n odd.

For a uniform alternating Z, use subspace Möbius inversion on the two kernels. Write A⊂ker Z, B⊂ker(Z_E+J). Put d=dim(A∩E), r=radical dimension of A∩E for J, e=dim A−d, b=dim B. The conditions are consistent precisely when B∩(A∩E)=0 and J(B,A∩E)=0: after quotienting by A, they prescribe the pairing of B with the image of E and no other constraints.

Define:
- G(n,k) the Gaussian binomial.
- S_i=|Sp(2i,q)|=q^(i²) product_(j=1)^i(q^(2j)−1).
- R(c,r)= product_(i=0)^(r−1)(q^(c−2i)−1)/(q^(r−i)−1), number of isotropic r-subspaces in E.
- μ(k)=(-1)^k q^binom(k,2).

For fixed d,r, the number of choices of D=A∩E is

    R(c,r) S_((c−2r)/2) / (S_((d−r)/2) S_((c−d−r)/2)),

because after choosing its radical, D/R is a nondegenerate subspace of R^⊥/R. Here d−r is even. The extensions A are counted by G(n−c,e) q^(e(c−d)); the admissible B by G(c−d−r,b) q^(rb) (subspaces disjoint from the radical in D^⊥). The remaining Z choices number

    q^[binom(n−d−e,2) − b(c−d) + binom(b+1,2)].

Multiply these four factors and μ(d+e)μ(b), and sum over d=0..c, r=0..min(d,c−d) of matching parity, e=0..n−c, b=0..c−d−r. This gives the exact count of fourth gluings transverse to all three marks among the q^binom(n,2) gluings transverse to U. The Möbius factors sum to zero for any nonzero kernel, so no partial failure survives.

Independent direct Pfaffian enumeration for n=4 and c=0,2,4 gave counts:
- q=3: 468,306,297;
- q=5: 12400,9900,9825;
- q=7: 100548,86142,85897.

For n=42,q=7 the exact probabilities (rounded) are c=0: .854591988581; c=2: .732507418784; c=4: .730371828641; c=40 and42: .730327466947. In the common r=2 earlier intersection case, c=40, adding a fourth compatibility condition reduces success to about 73.03% among candidates transverse to the first mark.

## 2. A more compact all-order rule for scalar gluing clocks

When c=n and n=2m, take U as one chart, and the other fixed charts W_λ as graphs of λJ, λ in any subset of F_q of size s, for J nonsingular alternating. These charts are pairwise transverse, and transverse to U. A candidate X transverse to U is the graph of Z. Its compatibility with all s charts is precisely the condition that the J-self-adjoint matrix T=J^-1 Z has no eigenvalue in the s-element set. We can read every probability from just three power series, with no matrix enumeration.

Let A_s(t) be the symplectic mass series: coefficient at t^m is number of J-self-adjoint operators avoiding the s eigenvalues divided by |Sp(2m,q)|. The value depends only on s. Indeed the Fitting decomposition for a named scalar λ orthogonally splits the λ-primary generalized eigenspace from its complement. Both are nondegenerate symplectic spaces: T−λ is self-adjoint, its eventual kernel and image are orthogonal complementary subspaces. The mass of nilpotent self-adjoint operators is the same series N(t) for every λ (translate by λ). Counting ordered symplectic decompositions contributes precisely the ratio of symplectic group orders, so removing one more named eigenvalue multiplies the series by 1/N. Inductively

    A_s = A_0/N^s = A_1^s/A_0^(s−1).

Put Q=q^-2. Total alternating matrices and the GL/Sp nonsingular form count give

    [t^m] A_0 = Q^m / product_(i=1)^m (1-Q^i)
    [t^m] A_1 = [t^m] A_0 * product_(i=1)^m (1-q^(-(2i−1))).

Both series have direct product expansions (compare coefficients in their Q-difference equations), therefore

    A_s(t) = product_(i>=0) (1-q^-3 Q^i t)^s / (1-Q^(i+1)t).

For the probability P_(s,m) of avoiding all s charts, divide its t^m coefficient by [t^m]A_0. The Q-difference equation gives the scalar recurrence

    P_(s,0)=1
    P_(s,m)=P_(s,m−1) +
       sum_(j=1..min(s,m)) (-1)^j binom(s,j) q^(j−2m)
       product_(i=m−j+1..m−1)(1−q^(-2i)) P_(s,m−j).

For s=1 this is the ordinary nonsingular alternating probability; s=2 gives the four-transverse case in part 1 at c=n. For s=q it tests the whole prime-field scalar clock. In particular P_(q,1)=0, P_(q,2)=(q−1)/(2q)*(1−q^-2). This is positive: the first nontrivial simultaneous compatibility is dimension four. One can also construct it by the companion of an irreducible quadratic and its transpose in the two symplectic shores.

For fixed q and s, the pole t=Q^-1 is the first simple pole, and the numerator evaluated there yields

    lim_(m->infty) P_(s,m) = product_(j>=1)(1−q^(-(2j−1)))^s.

Indeed multiplying by (1−Qt) gives an analytic function in |t|<Q^-2; extracting its constant pole residue proves the limit and an exponential error for any fixed radius between Q^-1 and Q^-2. Thus the scalar-clock exclusion events become asymptotically independent even though the finite matrices share every entry. At q=7,m=21 (42-dimensional gluing charts), s=2 gives .730327466946764 and the full seven-clock s=7 gives .332898409548369. All seven marks are checked in the same matrix register.

## 3. Transfer routes

- [Exact Pfaffian normalization of adjacent-edit rank survival](https://github.com/eliottcassidy2000/math/commit/b4c7afbc17eb448c4b2d179bb11045ea4f499f18): a previous finite Pfaffian separates shape distribution and rank-survival mass. Here the characteristic primary decomposition provides the normalization for simultaneous comparison gates.
- [Habiro scalar character clock](https://github.com/eliottcassidy2000/math/commit/ca0318de25dc1a3a662ae4b31b1a124ffde3ddff): conditioning on an external scalar can retain a joint dependency. Our all-order formula explicitly keeps the matrix and uses the independent primary summands only after a genuine orthogonal decomposition.
- [Residue 290 signed transport and scalar A000568 recurrence](https://github.com/eliottcassidy2000/math/commit/361f4e15bcade063f81d00323e841462ebf32c7b): the recurring rule is to compose the marked witness fibres before taking a scalar shadow. The Fitting block mass convolution is an exact example of that procedure, not an identity for A000568.

These are exact comparison-lattice statements, not a proof of the Moore graph, RH, or an absolute-shtuka existence theorem.

## 4. The full scalar clock becomes the symmetric-group derangement law

At s=q the all-order recurrence has a surprising F_1-style limit. For each fixed m, the j<m terms tend to zero as q→infty, while the j=m term tends to (-1)^m/m!. Thus

    P_(q,m) -> D_m = sum_(j=0)^m (-1)^j/j!,

exactly the probability that a uniform permutation on m letters has no fixed point. It is not just the eventual e^-1 coincidence: the entire finite-rank sequence is the derangement sequence divided by m!, including the first impossible rank m=1 and the first admissible rank m=2. No bijection is assumed. In fact uniformly over every m>=2,

    P_(q,m) = D_m − D_(m−2)/(2q) + O(q^-2).

Proof of uniformity. In the recurrence, the cumulative absolute contribution of the j<m terms, summed over all m, is at most (e−1)/(q²−1), because 0<=P<=1, binom(q,j)<=q^j/j!, and the remaining product is at most one. The j=m coefficient is binom(q,m)q^-m times product_(i=1)^(m−1)(1−q^-2i). The latter differs from one by at most 1/(q²−1). The former equals (1/m!)(1−m(m−1)/(2q)+E_m), where |E_m|<=m²(m−1)²/(8q²), by the first two Bonferroni inequalities for product_(i=0)^(m−1)(1−i/q) when m<=q. When m>q the coefficient is zero and the same bound holds since x−1<=x²/2 for x=m(m−1)/(2q)>=1. Therefore the sum of the absolute coefficient errors is O(q^-2): sum m²(m−1)²/m! =7e. Summing the first-order terms gives −(1/(2q))sum_(j=2)^m(-1)^j/(j−2)! = −D_(m−2)/(2q). This proves the uniform claim, even along growing m.

The full prime-field clock thus interpolates a finite matrix avoidance law and the exact symmetric-group no-fixed-point law, with an explicit leading correction. This is an instance of reading collective compatibility by a single same-frame comparison rather than treating each of q tests independently. It is not a construction of a universal arithmetic surface over F_1.
