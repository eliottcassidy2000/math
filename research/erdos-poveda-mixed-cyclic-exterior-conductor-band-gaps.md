# Mixed cyclic exterior conductor: exact bands in actual tournament stabilizers

2026-12-22. Follow-on to [the free-action exterior theorem](https://github.com/eliottcassidy2000/math/blob/936d35f37a30596af9ab71bd289e7e40b5d24ab9/research/erdos-poveda-free-odd-group-exterior-exact-degree-conductor.md), Shannon's [independent versus diagonal orbit action](https://github.com/eliottcassidy2000/math/blob/7dae600496da68cc3f18bc035941f0e3c109f7fc/research/shannon-exterior-decoder-independent-versus-diagonal-orbit-actions.md), and Poveda's separate cover-to-decoder step (Lemma 2.17). We obtain a complete formula for cyclic actions with mixed orbit sizes, including large bands of exactly integral splitting in actual full tournament automorphism groups.

## General regular quotient formula

Use the definitions of the free-action theorem: V=R[X], epsilon(e_x)=1, C_k=Lambda^k V, Z_k=ker contraction, and I_k the ideal of scalars c for an equivariant c-retraction onto Z_k. Work over any commutative ring R.

Suppose X contains an orbit Y=G/N, N normal, and the complement W0=X minus Y admits a G-equivariant map f:W0→Y. Equivalently each other vertex stabilizer lies in N. Write m=|Y|. For each subset A of W0, put H_A=Stab_G(A), q_A=|H_A/(H_A intersect N)|, j=k-|A|. Then the exact integer conductor is

    d_k = lcm { q_A/gcd(q_A,j) : A subset W0, 1 <= j <= m-1 },
    I_k = d_k R,

where the empty lcm is 1. No group-action freeness is assumed on X.

Proof. Replace each complementary basis vector e_x by w_x=e_x-e_(f(x)). This invertible triangular G-equivariant basis change gives V=R[Y] plus R[W0], with augmentation zero on the latter. At degree k the exterior chain and its kernel split by j and by G-orbits of subsets A in the second exterior factor. For each subset orbit the block is Ind_H^G(Lambda^j R[Y] tensor R_chi), with chi the sign of H on A. Its kernel is the induced cycle submodule. On Y the H-action factors through the free action of H/(H intersect N); twisting by chi changes no scalar-retraction condition. By the already proved free-action theorem the local ideal is exactly (q_A/gcd(q_A,j))R; endpoint degrees 0,m have ideal R. Inducing each retraction gives a section on its block, and taking direct sums gives the upper bound. Conversely, compress any global retraction to this G-invariant block, then restrict to H and compress to the single identity coset. Both compressions preserve scalar action on the respective kernel. Untwist chi, apply the free-action lower bound. Therefore the global ideal is the intersection of the displayed integer ideals, equal to their lcm ideal even in torsion rings: reduce to nested powers at each prime and use comaximality across primes. QED.

## Exact cyclic prime-power recipe

Let P=C_(p^a) act with orbit sizes p^b=m, L_1,...,L_r, each >=m. Every larger orbit has a canonical equivariant projection onto the smallest. Let H_h have index p^h (0<=h<=a). It acts on the i-th other orbit in cycles of length ell_i=p^max(0,v_p(L_i)-h). The possible sizes t of H_h-invariant subsets are exactly the support of

    B_h(z) = product_i (1+z^ell_i+...+z^L_i).

For h<b retain that level iff the support meets [k-m+1,k-1]. The invariant subset then has t divisible by p^(b-h), so gcd(p^(b-h),k-t)=gcd(p^(b-h),k). We obtain

    v_p(d_k) = max(0, max_retained_h (b-h-v_p(k))).

Why testing containment rather than exact stabilizer works: the quotient image size of any H_h-invariant subset's actual stabilizer is at least that of H_h; conversely the actual stabilizer itself occurs in the scan. Thus the two maxima coincide. Empty interval means no relevant degree block. For arbitrary cyclic order, apply this recipe to each Sylow subgroup's orbit histogram and multiply its prime powers. Restriction gives the lower bound; transfer from Sylows (index prime to p) and Bezout with the integer conductors produces the upper bound. No subset-orbit enumeration is required, only bounded digit support. This is an exact receiver for mixed sizes, not a lower estimate from average orbit information.

With exactly two orbits m=p^b and L=p^a, the formula reduces to

    d_k = max_{max(0,k-m+1)<=t<=min(L,k-1)}
          q(t)/gcd(q(t),k-t),
    q(t)=max(1,gcd(L,t)/(L/m)).

The interpretation of gcd(L,0)=L is essential. A t-subset of a cyclic L-orbit with stabilizer of order gcd(L,t) always exists: take a union of cosets of that subgroup, whose stabilizer cannot be larger by divisibility of t. The formula also follows directly from the quotient theorem.

Examples (degrees one through n-1):
- 3+9: 3,3,1,1,1,1,1,1,1,3,3. All 512 subsets of the nine-cycle independently checked by literal cyclic rotations.
- 9+27: first eight degrees 9,9,3,9,9,3,9,9; degrees 9 through 27 have 1 at multiples of 3 and 3 elsewhere; final eight repeat the first eight.
- p+p^a with a>=2: conductors p exactly at k=1,...,p-1 and k=p^a+1,...,p^a+p-1, and 1 everywhere between. Note the degree-two conductor p, as required.

## These are full tournament automorphism groups, not only marked subgroups

For odd 3<=m<L, m|L, use two directed carousel tournaments Y=Z/m and W=Z/L (x→x+d for d=1,...,(size-1)/2). Between them let w→y exactly when y=w mod m, and y→w otherwise. The large orbit score is (L+1)/2, the small orbit score is (m-1)/2+L-L/m, strictly larger. Hence every automorphism preserves the two blocks. Each carousel has full cyclic translation group: the outneighbors and inneighbors of a fixed vertex are each transitively ordered, so its stabilizer is trivial; all translations are automorphisms. The cross-arcs then force the small shift to be the large shift modulo m. Thus the full automorphism group is C_L, with orbits m,L, and the formula applies literally. In particular the twelve-vertex 3+9 tournament has seven consecutive degrees (3 through 9) admitting an integral symmetric retraction, although its degree-one and degree-two conductor is 3. This contrasts Shannon's independent rotations (same orbit sizes in the equal-size case but not synchronized).

## Archive roots and scope

- [March S293 relabeling rather than complement](https://github.com/eliottcassidy2000/math/commit/f24d0ac142a1a052d6f5e1b07dd0584af049c2c2), which compared Hamilton-path fiber profiles with cyclic vertex shifts: the mixed carousel construction has a literal forced synchronization of two relabeling clocks.
- [June S705 signed LRC cyclic homometry](https://github.com/eliottcassidy2000/math/commit/fe52ba71e57264ed55006dd67214dd5b4b88b705), which reads folded circular differences through autocorrelation and shows why a histogram can lose named phases. Here subset stabilizer divisibility, not just total orbit-size gcd, restores the exact exterior cost.
- [July THM-527-A finite-Vmax gap glue](https://github.com/eliottcassidy2000/math/commit/26c7afa07c7a4a93b379322c5894b0a419d0584f), which compares good-set arcs with actual period-grid hits rather than assuming a density implies one. Here the interval hit by bounded digit-support B_h is the exact degree-dependent witness rather than a density approximation.

The formula does not determine arbitrary noncyclic transitive stabilizers (such as the full Paley(27) stabilizer), does not constitute a proof of an Erdős conjecture, and does not imply Poveda's set-theoretic theorem. It does give an all-size, exact nonfree family and a concrete construction for tournament metagraph experiments.
