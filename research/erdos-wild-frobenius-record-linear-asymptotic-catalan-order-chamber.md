# Exact linear asymptotic of wild Frobenius record signatures

2026-12-22. Strengthen [Euler's factorial correction](https://github.com/eliottcassidy2000/math/commit/fd89fe6f6b24a2046587ccbd6fe08189765cf901) and [Kaczynski's two-border quotient](https://github.com/eliottcassidy2000/math/commit/755b3fede7b2712a33b292b538fa8d8f4c9b1d4d) by preserving the true valuation-grid density and replacing the two disjoint reserved bands with a coupled rectangular Young order chamber.

For fixed prime p and depth j tending to infinity, write

    A_p = log_p(p-1) - 1/2 + log_p(e).

Then the one- and two-border intrinsic signature counts satisfy

    log_p S_one(j) = j²/2 - j log_p(j) + A_p j + O_p(log²(j+2)),
    log_p S_two(j) = j²   - 2j log_p(j) + 2 A_p j + O_p(log²(j+2)).

In particular the previously undetermined linear coefficient is explicit. For p=2 it is log_2(e)-1/2 ≈0.942695 per border. This counts filtration signatures, not all unmarked Artin algebras.

## 1. Equal-volume quantization of the exact valuation grid

Set n=p^j. At stage v (0<=v<j), a new record is an integer in [1,n-1] of exact valuation v and strictly smaller than the old one; it may instead leave the record unchanged. There are

    N_v=(p-1)p^(j-v-1)

possible new values. Divide [0,n) monotonically into N_v equal half-open cells of length L_v=n/N_v=p^(v+1)/(p-1), and map the kth cell to the kth admissible integer. Denote the resulting monotone quantizer Q_v. In each period p^(v+1) there are exactly p-1 allowed integers and p-1 cells, so |Q_v(x)-x|<=delta_v=p^(v+1) throughout. This is the true density factor missing if every grid point is treated as merely spaced p^v.

Choose m=max(0,j-ceil(3 log_p(j+2))-2). The final j-m stages contribute an upper factor at most prod_(v>=m)(1+N_v) with log O_p(log²(j+2)). They may be frozen for the lower bound. For the early stages sum delta_v=O_p(n/(j+2)^3), and N_(m-1) grows at least on the order of j³.

## 2. One-border upper bound with omissions

Fix an active subset of early stages v_1<...<v_h. Each legal descending string gives a disjoint box of volume prod_i L_(v_i), namely the product of its quantization cells. For adjacent stages i,i+1, the associated real coordinates can violate the descending inequality by at most delta_(v_i)+delta_(v_(i+1)). Shift coordinate i upward by the sum of these error bounds over subsequent adjacent pairs. All shifted boxes then lie in the descending chamber of an interval of length n+2 sum_(v<m)delta_v. Its volume is (n+2 sum delta)^h/h!. Thus their number is at most

    exp(O_p(j^-2)) prod_active N_v / h!.

Let M_m=prod_(v<m)N_v / m!. Relative to M_m, omitting a set D costs a factor m!/h! / prod_(v in D)N_v <= prod_(v in D)(m/N_v). Summing over all active subsets gives at most

    M_m exp(O_p(j^-2)) prod_(v<m)(1+m/N_v)
      = M_m exp(O_p(j^-2)),

because sum_(v<m) 1/N_v=O_p(j^-3). The trailing stages only contribute the previously stated log² error. This upper bound treats every optional record honestly; no exponential factor for subsets is needed.

## 3. Lower bound: shift the chamber BEFORE quantizing

Set B_v for v<m to decreasing nonnegative integer offsets such that B_v-B_(v+1)=delta_v+delta_(v+1)+1 and B_(m-1)=0. Let L=n-B_0-3p^m-2, positive for large j. Then L/n=1-O_p(j^-3). Start with any descending continuous tuple x_0>=...>=x_(m-1) in [0,L]^m and quantize r_v=Q_v(x_v+B_v). The offset gaps ensure r_v>r_(v+1); all choices are actual record values and lie below n-p^m, even after quantization. Each signature has preimage volume at most prod L_v because it fixes the record in each stage. The ordered chamber volume L^m/m! therefore gives at least

    (L/n)^m M_m = exp(-O_p(j^-2)) M_m

different one-border prefixes; freeze all remaining stages.

Together the bounds imply log_p S_one = log_p M_m + O_p(log²(j+2)). Since

    M_j = prod_(0<=v<j) (p-1)p^(j-v-1) / j!
        = (p-1)^j p^(j(j-1)/2)/j!,

and log_p(M_j/M_m)=O_p(log²(j+2)), Stirling immediately gives the claimed exact linear coefficient.

## 4. Two-border lower bound: the Catalan chamber

Use the same offsets and quantizers for two simultaneously recorded chains. Consider variables x_v,y_v in [0,L] at every early stage v. Require both sequences nonincreasing and x_v<=y_v. Their order poset is the rectangle of two rows and m columns. Among all (2m)! orders of distinct continuous coordinates, exactly Catalan(m)=(2m)!/(m!(m+1)!) obey these inequalities (equivalently the two-chain ballot condition). Thus the chamber has volume L^(2m)/(m!(m+1)!).

Quantize both sequences at each stage using the same Q_v and B_v. Monotonicity preserves x_v<=y_v after quantization; stage offsets force strict decrease down both histories. All records are below n-p^m, hence visible in the exact two-border decoder at every early stage. The sorted pair of records at every stage is precisely the output signature; no two different such sorted arrays are identified by hidden stream assignment. Each signature has preimage volume at most prod L_v². Consequently at least

    (L/n)^(2m) M_m²/(m+1)

signatures occur. This chamber avoids the artificial exp(-Theta(j)) loss from reserving disjoint ranges for the two streams. Its only extra cost is the Catalan factor 1/(m+1). The upper bound S_two<=S_one² follows from taking the unordered pair of actual one-border histories and applying the deterministic visibility quotient. Combining completes the second formula with the SAME doubled linear coefficient and O_p(log²(j+2)) error.

The Catalan factor is an explicit lower-bound chamber comparison, not a claim that the exact full quotient has asymptotic ratio 1/(j+1). The last O(log j) stages and histories with inactive records remain outside the leading comparison.

## 5. Three source-pinned connections

- [March S164 tournament staircase hook lengths](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): a Young shape packages an exact ordering constraint. Here the rectangle replaces disjoint interval assignments; the Catalan linear-extension count is the actual volume ratio.
- [August THM-3362 ordered-simplex Berggren factorial moments](https://github.com/eliottcassidy2000/math/commit/28141e54b87e8b2bac999ecf34dad6242c89cae9): a radial simplex factor is separated from the angular constraints. Here quantization density is the radial bulk product and the factorial is the ordered angular chamber cost. No claim of a factorial-conjecture proof.
- [June two-point Paley free-cumulant Catalan law](https://github.com/eliottcassidy2000/math/commit/3cb7bc96e378b102d4be2f2d3cdee4224e3c85c6): the Catalan sequence originates from actual admissible nested orders rather than treating every pair independently. Its occurrence here is via two-chain ballots, not an identity with free cumulants.

This refines the wild minimum Artin algebra model and the information budget of marked Frobenius filtrations; it is not a period or absolute-shtuka theorem.
