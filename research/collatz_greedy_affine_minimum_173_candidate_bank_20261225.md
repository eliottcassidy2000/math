# Exact affine greedy cooldown minimum with at most 173 candidates — arbitrary band and precision

2026-12-25. Sharpens the [greedy reverse loss](https://github.com/eliottcassidy2000/each-problem/commit/7db426ab88d1b5c7ad7c28faf6dcb8b1de6fdda1) branch guards and the just-reported 406-candidate uniform bank. No range tree, residue table, hull or full 3^d precomputation is required.

Let x_i=x0+Delta*i for i=0,...,K-1 (positive integers, gcd(Delta,3)=1), and let lambda>=0 be a rational linear price for the physical index. The task is to compute exactly
 min_i [W_d(x_i)+lambda*i],
where W_d is the optimal d-block reverse cooldown loss. For arbitrary d>=0, K>=1, lambda>=0, it suffices to evaluate W_d at no more than **173** explicit physical indices. Computing the residue class uses one inverse modulo a power of 3; the arithmetic cost of each W_d evaluation is d elementary updates. The result is an upper bound on the constant, not a proof that it is sharp.

Proof. Put z=3/4. If lambda>=1 or d=0, choose i=0 (W_d<1). Otherwise truncate K to K'=min(K,3^d): W_d is periodic modulo 3^d, so later repeats cannot improve a nonnegative price. Choose
 r=min(floor(log_3 K'), floor(log_4(1/lambda)))
for lambda>0, and r=floor(log_3 K') if lambda=0. Thus r<=d and the least representative x_i=1 mod3^r fits in the band. Write q=lambda*4^r, so 0<=q<=1. For any witness depth s<=r, the least x_i=1 mod3^s costs at most U_s=z^s+lambda*(3^s-1). On the other hand if v_3(x_i-1)=j<d, the first forced zero after j greedy 10’s costs at least z^j/2.

For r>=4 split into three ranges, using simple rational comparisons.
1. q<=1/2: choose witness s=r, so U_s<=1.5 z^r. Since (1/2)z^(-4)=128/81>1.5, all minimizers have v_3(x_i-1)>=r-3. If r was height-limited then K'<3^(r+1), giving at most 81 such representatives. Otherwise price limited r and q>1/4, so i<=U_r/lambda<5*3^r, giving at most 135.
2. 1/2<q<20/27: choose s=r-1; U_s/z^r<=4/3+q/3<128/81. Force the same r-3 residue. The price cap is i<3*3^r, giving at most 81.
3. q>=20/27: choose s=r-1; U_s/z^r<=5/3. Since (1/2)z^(-5)=512/243>5/3, all minimizers have v_3(x_i-1)>=r-4. Price caps i<=((4/3)/q+1/3)3^r<=(32/15)3^r, so one residue class modulo 3^(r-4) contributes at most 173 indices (32/15*81=172.8).
For r<4 there is no need to force a nontrivial residue: the height-limited case has K'<3^(r+1)<=81, otherwise the price cap from s=r is i<5*3^r<=135. For lambda=0 only the height-limited case arises. These cases exhaust the domain.

To implement, use the exact rational upper cost U_s, cap i at min(K'-1,floor(U_s/lambda)) when lambda>0, and enumerate the single residue class i=Delta^(-1)(1-x0) mod3^max(0,r-3) or 3^max(0,r-4) as specified. For r<4 use modulus 1. No approximation is involved; the actual interval can be arbitrarily short. The same reasoning for W_infinity omits the finite period truncation but provides the candidate bound for positive lambda, with the separate uniform (3/4)^d evaluation error.

Exact replay: 2,000 random finite panels, d=1..8, K<=350, integer x0, power-of-two Delta and dyadic lambda (including zero), compare against full first-period scans in BigInt. All optima agree; largest examined candidate bank was 171. The proof covers arbitrary depths, bands and rational prices, not just those panels.

Archive bridge: [adaptive unit information](https://github.com/eliottcassidy2000/math/commit/75a89647f85171dc05e565d73a74481624465c6c), [physical-band completion](https://github.com/eliottcassidy2000/math/commit/f1b0b8b04948e6bbeab499ca6e4bedc2c49cfc35) and [interior CRT non-descent guard](https://github.com/eliottcassidy2000/math/commit/e1a843c404bef61db6357ca1a2c2bcbdafb01e56). The new bound is a deterministic minimization certificate, not a new cone exclusion by itself.
