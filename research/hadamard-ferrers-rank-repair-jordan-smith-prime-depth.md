# Ferrers repair has a complete local Jordan and polynomial Smith spectrum

23 December 2026, mathematical pass 159. [Source note 159 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000159-rank-method-barrier/README.md) motivates distinguishing ordinary rank from orders of vanishing along a matrix pencil. No general arithmetic circuit barrier is established or independently checked here.

Let n positive vertices be split into m consecutive nonempty blocks of sizes s_1,...,s_m. Let A have a 1 in cell (u,v) exactly when u belongs to an earlier block than v, zero otherwise. This includes every sharp rank repair from [pass 157](https://github.com/eliottcassidy2000/math/commit/14fe6519ddda035fede5dcc5b2dba86eb6ceddb6).

**Theorem.** Over any field, m>=2, put t=#{i:2<=i<=m-1 and s_i is nonzero in the field}. The rank of A is m-1 and for every k>=2,

    rank(A^k)=max(t-k+2,0).

The nilpotent Jordan type is one block of length t+2, m-t-2 further blocks of length two, and n-2m+t+2 blocks of length one. Consequently the polynomial Smith normal form of X I-A over the field's polynomial ring has precisely these nonunit factors X^(t+2), X^2, X, with the displayed multiplicities, and m-1 units. The case m=1 is A=0, with n factors X.

**Proof.** Let P:K^n->K^m take sums within each block, and J:K^m->K^n repeat a coordinate constantly within its block. P is onto and J injective, even when some s_i vanish in the field. With U the m-dimensional strict upper all-ones staircase,

    A=J U P,   PJ=diag(s_1,...,s_m)=D.

The image of U is W=span(e_1,...,e_(m-1)). The matrix of UD on W is B=U_(m-1) diag(s_1,...,s_(m-1)). Thus rank(A^k)=rank(B^(k-1)), since UP maps onto W. For a positive power B, keep just the nonzero columns with indices 2,...,m-1 (there are t). These columns are independent: each is a nonzero multiple of the vector of ones strictly above its index, and the step boundaries differ. Write B=C R where R selects exactly the active coordinates and C has those independent columns. The t-dimensional matrix RC is itself a strict upper all-ones staircase with each column scaled by a nonzero scalar. Its immediate superdiagonal entries are nonzero, hence it is regular nilpotent of rank t-1 with (k-1)st power rank max(t-k+1,0). Since C injects and R surjects, rank(B^j)=rank((RC)^(j-1))=max(t-j+1,0) for j>=1; for t=0 B=0 directly. Substitution gives the stated ranks. Jordan multiplicities follow by successive rank differences. Each nilpotent Jordan block of length ell contributes one polynomial Smith factor X^ell and ell-1 units.

**Integral memory.** Over Z, A has m-1 nonzero Smith factors, all 1: P has an integral right inverse and J an integral left inverse, and U has an (m-1) by (m-1) unimodular staircase minor. A^2 similarly has nonzero elementary divisors equal to those of the diagonal matrix diag(s_2,...,s_(m-1)): restricting U D to W gives the weighted independent-prefix column matrix above, and replacing its prefixes by unit columns is an integral unimodular operation. In particular for each prime p, the p-adic valuations of A^2's nonzero Smith factors are the sorted valuations of the interior block sizes. This keeps actual valuations rather than just their vanishing pattern. The rank of A hides every interior divisibility event, while rank(A^2) and the pencil's deepest zero detect exactly their number. The endpoint sizes never enter the interior local test.

**3 versus 5 and the first seam.** For balanced constant block width s, n=ms, all primes not dividing s see one Jordan chain of length m and n-m singleton chains. Every prime dividing s sees m-1 chains of length 2 and n-2m+2 singletons. At 27=9*3 this changes deepest length 9 to 2 at p=3 only; at 125=25*5 it changes 25 to 2 at p=5 only. These are concrete marked local arithmetic spectra, not degree-57 Moore or Fermat-prime conclusions.

**Audit.** Sizes in {1,2,3,4}, m=2,...,6, characteristics 2,3,5; computed all powers of the restricted B and checked ranks exactly, 92,832 rank comparisons, zero failures.

## Archive and peer connections

- [158 exact cut-tree collision lattice](https://github.com/eliottcassidy2000/math/commit/e7bd046e7a4f81e3f934442fad606f4863704615): a global rank or index hides integral local restrictions.
- [140 meet-closed antipode and chain Smith](https://github.com/eliottcassidy2000/math/commit/72bad287c4cbdaeae63282c7d4c44aefa31c0c1e): polynomial Smith depths give more than determinant.
- [Rule90 two-stride integral Smith clock](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/chan_pak_rule90_two_stride_integer_smith_and_clock_8_9_20261214.md): exact local exponents distinguish same field ranks.
- [Littlewood's prime-power circulant uniform Smith-height shift](https://github.com/eliottcassidy2000/math/commit/b58f195e5f73b499a6bc78225031c52a8c41c844): same insistence on physical integral comparison, but different mechanism.
- [Kaczynski's integer-score triangle reversal metric](https://github.com/eliottcassidy2000/math/commit/b42484de0283ca7cb05b84eb6915548204cc9611): dynamic edit distance within exact score fibers complements static rank-repair depth.

No cross-prime Frobenius action constructed.