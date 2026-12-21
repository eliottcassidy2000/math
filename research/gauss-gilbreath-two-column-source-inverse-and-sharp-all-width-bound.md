# Exact inverse and support frontier for two-column Gilbreath defects

Companion to the [all-deficiency source theorem](https://github.com/eliottcassidy2000/math/blob/ee1919938729a78c6f69ef22569166036adf6eb7/research/gauss-gilbreath-two-column-graded-defect-source.md). Let n be the number of sites, n/2<k<n the number of old shores, h=2k−n, u=n−k and m=n−1. We work in the unit-displacement model with the normalized bulk row, not the prime-2 boundary.

## Exact inverse and arithmetic budget

For a candidate literal third row w of length m−2, solve e_(i+2)=e_i XOR w_i by forward substitution on the even and odd index paths. There are four candidates, corresponding to the two independent initial bits. Let z be the number of ones in e, which are equal-shore bonds. Then the candidates giving precisely k old levels are **exactly** those with z in {h−2,h−1,h}∩[0,m]. The numbers of oriented two-shore tapes for those weights respectively are 1,2,1. In particular, the two path bits suffice to reconstruct the source, and no further consistency scan is needed.

Indeed each bond outside e flips the binary shore, while a marked bond repeats it. The count of flips is m−z; successive flip directions alternate. The old word i−b_i has 0 at a 0→1 increment, 2 at a 1→0 increment, and 1 at a repeat. Its number of distinct levels is n minus the count of 0→1 flips, which must be u. Thus the flip count is 2u+1,2u or 2u−1; its starting value is fixed in the odd cases and unrestricted in the even case. If w is nonzero then at least one repeat occurs, which also supplies a consecutive difference of 1 in the old word so that its normalization is primitive.

The maximum sparse-source budget h may determine e before either bit is read. In particular for 2h<floor(m/2) the source is unique when it exists: any two candidates differ by a whole parity path or by both paths, hence at least floor(m/2) entries. As a sharper individual test, calculate the two path weights z_0,z_1 for the seed (0,0); switching the seed in path j changes that weight to m_j−z_j. The four tests are therefore scalar sums rather than a search over binary tapes. This is a finite, two-shore version of [the exact cyclic odd/dyadic split](https://github.com/eliottcassidy2000/math/commit/7ae7408264c779294bc4ecde76a52d70b59f46a7), although open-path parity registers replace primary factors.

## Maximum possible support at every width, not just the sparse regime

Let m_0=ceil(m/2), m_1=floor(m/2). For 0≤t≤r define F(r,t)=min(2t,2(r−t),r−1). The exact maximum number of ones in the visible third row in this model is

    max over z ∈ {h−2,h−1,h} and 0≤t≤m_0, 0≤z−t≤m_1
        F(m_0,t)+F(m_1,z−t).

Here F(r,t) is the maximum number of unlike neighbors on a path of length r with t ones. Each minority site supplies at most two changes and the path has at most r−1 edges. Alternation between symbols attains the minimum of these bounds: center the minority letters in distinct gaps between majority letters when their counts differ and alternate all letters when balanced. The two paths can be filled independently at their specified weights, then the prior inverse lemma lifts their union to a k-shore tape. The formula gives the exact cutoff when 2h overstates the capacity; for n=11,k=8 it is 8 rather than 10. As usual this is a model maximum, not a claim that consecutive primes attain it.

## Prime consequence at arbitrary deficiency

In a physical unit-carrier fit to consecutive odd primes, write the half-offsets as s i±b_i. At any equal-shore bond the half-gap is s; the existence of the bond and integral half-offsets makes s integral. Cutting at all z equal bonds splits the n sites into z+1 alternating blocks. The longest has at least ceil(n/(z+1)) sites. One index parity in that block supplies an actual prime arithmetic progression with at least ceil(n/[2(z+1)]) terms and common difference 4s. Thus each odd prime up to ceil(n/[2(z+1)]), smaller than the starting prime, divides s. In particular a half-gap cap B forces the primorial over these odd primes to be at most B; using z≤h makes this test depend only on n,k. This extends [the one-hole progression obstruction](https://github.com/eliottcassidy2000/math/commit/3dec3379a67f8b75207330d5373420b813531dfb). For a given observed row, testing the four source candidates gives a stronger prime constraint: use the actual longest alternating block of each source rather than its average lower bound. This keeps the marked seam before applying a wheel, instead of reconstructing it from wheel residues, which [can lose that bit on actual primes](https://github.com/eliottcassidy2000/math/commit/227c9dfa1d8433ba51d07fee457d6fc45c2bc7f0).

Exact verification: 207,528 named source/width/shore-count cases for 4≤n≤15, enumerating both raw starting bits and direct third-row weight.
