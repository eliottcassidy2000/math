# The all-place capacity differs from rational capacity on exactly one Bott shore
2026-12-23. Consequence of [all-rank Clifford capacity](https://github.com/eliottcassidy2000/math/commit/1daf7ddf8f7770d7850439a541619721651de1eb), with peers' independently concurrent formula.

For n>0, v=ν₂(n), let K_loc(n) denote largest plane count for which a uniform equianharmonic bank of that rank exists separately over R and EVERY Z_p, without requiring local simultaneous isomorphism. Let K_Z(n) be the rational/integral capacity in the linked proof.

**Exact:** K_loc(n)−K_Z(n)=1 if v≡2 mod4 and zero otherwise. The difference is not a failure of Hasse–Minkowski for forms: it is the distinction between module index and degree after changing centers.

Proof. For r=2h Clifford generators, the global algebra is a matrix algebra over Q or a quaternion division algebra. The field-module dimension divisibility condition is attained at a ramified place whenever the quaternion is nonsplit. For odd r=2h+1, the center is Q[t]/(t²−D), D=(−1)^(h+1)(2h+3). In h≡0,2,3 mod4 the odd algebra is split over its center. If D is nonsquare, a prime dividing its squarefree part oddly (or a real place for D<0) detects the doubled center degree, so the global least rank equals the least rank common to all completions. In the only remaining case h≡1, D>0 and D≡5 mod8. The Hamilton quaternion splits at every odd finite prime, and at 2 it splits after nonsplit quadratic base change. At R the center splits, so only the quaternion dimension factor remains. Hence local minimum common rank is 2^(h+1), versus the global 2^(h+2). Every multiple is achieved at each place; a stable full Z_p lattice exists by the integral monomial order argument. Maximizing the count shows exactly the claimed one-plane gap.

The *nonperiodic* global losses at maximal real capacity are separately visible through a single finite place:
- v≡0 and v+1 not a sum of two squares: any odd prime p≡3 mod4 with odd valuation in v+1 forces the even Brauer class (−1,v+1) nonsplit locally.
- v≡3 and 2v+3 nonsquare: any odd prime dividing 2v+3 with odd valuation makes the odd center a quadratic field locally. This forces double rank. Such a prime exists because 2v+3 is odd and positive.
- v≡2: NO finite place and no real place detects the missing final global plane; all local existence tests pass.

Using the ordinary real Clifford table, the maximal real bank has count 2v+3,2v+2,2v+2,2v+4 for the four residues. Thus the rational capacity is at most ONE below the real one at every valuation, and it is one below exactly at the two exceptional arithmetic failures and the v≡2 shore.

This sharpens the older [quaternion real signature read budget](https://github.com/eliottcassidy2000/math/blob/aea3f37fa2a12c5833055e84af69e47a3a6b542f/research/quaternion-cyclotomic-norm-signature-and-sharp-real-port-budget.md): sometimes the real read closes the missing sign; here even all real and finite existence reads leave a degree/index incompatibility. No absolute shtuka global section estimate follows.
