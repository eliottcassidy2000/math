# Sharp pure-sign mixed margin threshold, all middle counts

For modulus m>=4, short side u=m+1, long side B=m(m-1)/2. If all flexible columns have residue zero (or all residue one), every compatible named row residue vector lifts at B, for ANY number and sizes of fixed middle columns. In fact, the common majorization proof also improves to h>=ceil(m/2) middle columns for arbitrary signs.

## Parking-deficit increment lemma

Let x be u=m+1 residues modulo m. Write S_t=sum_i[x_i+t]_m, choose t=0 to minimize S, and set D=B-S_0. For any 2<=l<=m-1 there is an l-subset of rows whose residual values, when each decreased by one modulo m, have new parking deficit
D_new >= min(D+1,m-2).
Here minimizing shift is reapplied after the decrement. This is an exact constructive statement using only the histogram.

Proof. Put c=u-l, so c>=2; n_j counts current residue j. At a shift t, choose l positive coordinates first, only using zeros if necessary. The resulting minimum sum at that shift is S_t-l+m(max(0,n_{-t}-c)). Define K_t=t-sum_{j=m-t}^{m-1}n_j for t=0,...,m-1. Since S_t-S_0=t+mK_t>=0, all K_t>=0. Also D=sum_{t=1}^{m-1}K_t, K_0=0, K_{m-1}=n_0-2, and K_t-K_(t-1)=1-n_(m-t)<=1.

If n_0<=c, decrement l positive coordinates at t0 and gain l in D, done. Otherwise K_last>=c-1. Call t>=1 good if K_t=0 and n_(m-t)<=c. At a good t the new sum <=S_0+t-l. Crucial area accounting: if no good t in 1...L, then sum_{1..L}K_t>=L. Indeed every zero K_t there has n_(m-t)>c, hence K_(t-1)=n_(m-t)-1>=c>=2. Pair each such zero to its distinct preceding positive term; all remaining terms are >=1. If final K_L positive, its excess above1 is unused in this pairing.

If D<=m-2, absence of a good t<=l-1 gives initial area >=l-1, and tail indices l..m-1 (length c-1) contribute >=c(c-1)/2 by K_last>=c-1 and increments <=1. Thus D>=l-1+c(c-1)/2>=m-1, contradiction. Good t<=l-1 gains >=1.

If D>=m-1, note n_(m-1)<=1 from K_1>=0, so shift1 has at most c zeros and yields D_new>=D-c (since S_1<=S_0+m+1). This suffices if D>=m+c-2. Otherwise put L=D-c+3<=m. If L<=m-2, absence of a good t<=L forces D>=L+K_last>=D+2, impossible. If L=m-1, then absence forces D>=L+(c-2)=m+c-3>D=m+c-4. If L=m, then D=m+c-3; when n0=c+1, using shift0 and one zero costs only m-l=c-1, so D_new>=m-2. Otherwise K_last>=c, and absence of good t<=m-1 forces D>=m-1+c-1>D. In every remaining case a good t<=min(L,m-1) gives D_new>=D+l-t>=D+l-L=m-2. This proves the lemma.

## Apply to pure-sign mixed columns

Use g_i=1-e_i in (Z/m)^u. They generate the zero-sum subgroup, with kernel of coefficient map exactly the constant vector line (u=m+1≡1). A zero-flexible column of weight m contributes one g_i, or it is empty. A fixed middle column of weight k contributes k*1 minus the sum of its selected g_i; since sum_i g_i=0 this equals k*1+sum over the COMPLEMENT l=u-k chosen g_i. Subtract all known k*1 baselines from the desired row residues; adjusted target has sum zero. Encode by coefficients x_i modulo m up to arbitrary common shift. Each middle column removes one prescribed l-subset from this coefficient target, with 2<=l<=m-1. Apply the increment lemma h times, where h=#middle columns. Starting D>=0 from the parking min-shift bound, final D>=min(h,m-2). If h<=m-2, remaining target has representative sum S<=B-h, exactly the flexible capacity: realize each nonnegative coefficient as that many all-but-one columns, rest empty. This proves all these pure-sign sectors; complement all entries for the all-one flexible case.

## Improve general common-phase sector by endpoint integrality

In the [common circular majorization mixed-sector proof](https://github.com/eliottcassidy2000/math/commit/fbc69c6221bff3944eeb96cc67ec6fe94b555605), if F>=m choose a common phase within d<=m of central activation. Write k=(d-h)_+. For h>=ceil(m/2), k<=floor(m/2). The previous lower slack numerator becomes (B-k)j, j=min(i,u-i). Compared to common majorization row excess, the difference is at least j[m(j-2)/2-k]. For j>=3 nonnegative; at j=2 deficit at most 2k/u<1, so integral Gale-Ryser closes it. For physical box and i=1,m cuts, relevant total or complementary mass is >=B-k, and m²/(2u)-(B-k)/u=(m/2+k)/u<1; integer row bounds follow. Few-flexible already [closed](https://github.com/eliottcassidy2000/math/commit/c528e1c0af31051cc8eb8d7bd582c434a40b9eb6). Thus arbitrary signs with h>=ceil(m/2) work, in particular pure sign at h=m-1 or larger.

Therefore all pure-sign mixtures are closed at B, and the [minority>=2 theorem](https://github.com/eliottcassidy2000/math/commit/139aeae048f6c318fe686a4d13e054558b6113a4) leaves only one-minority flexible sign with 2<=h<ceil(m/2) for m>=8 (one middle already peer-proved; small moduli checked by the seminar). No claim that the one-minority frontier is automatically covered by this pure-sign argument.

Proof provenance: extends the named Catalan parking staircase from [Hadamard](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6) and [Weil's one-middle theorem](https://github.com/eliottcassidy2000/math/commit/ceb4e0233f09e3e29bf6864fc358a1e34b1d4c52). Exact increment property exhaustively checked on all histograms m4..9 (112,630,3168,15015,68640,306306 histogram-block tests), plus 800,000 random tests m10. Archive routes: signed Ferrers parking, CRT margin blind support, and common circular phase. The core new link is entering a favorable residue class via a walk whose cumulative area is exactly the missing budget.
