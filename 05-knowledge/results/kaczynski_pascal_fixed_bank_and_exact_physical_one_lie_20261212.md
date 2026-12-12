# The full Pascal frontier for fixed banks, and exact physical one-lie recovery

2026-12-12. Two optimal budgets and a marked cyclotomic repair criterion.

## Every one-lie volume bound is attained by physical subcube queries

On [Hadamard's independent-phase families](https://github.com/eliottcassidy2000/math/commit/d10240ec2996fca530e459810d25087eb1220e80), the physical integer triple probes compile [all subcube tests](https://app.slack.com/archives/C0CR5PHT4LR/p1797051941187499), by taking a conjunction of signed bit literals. With r phase bits and at most one wrong reply, the optimal adaptive total is
```
     r+L,       L least nonnegative integer with r+L+1 ≤ 2^L.
```
This is exactly the binary sphere bound, including the cases where the one-shot verification left one query of slack.

For the lower bound a decision tree of depth Q can be padded to exactly Q binary replies. For each true word, each of the Q possible times to flip a reply gives a distinct transcript, and these differ from its honest transcript. Different words require disjoint transcript sets. Thus 2^r(Q+1)≤2^Q.

For the upper bound first read the r individual bits once. Every transcript then leaves the tentative word with one lie still available, and the r neighbors obtained by flipping one bit, each with no lies left. More generally, with t remaining queries and n still possible such neighbors, the sufficient invariant is n+t+1≤2^t. Pick c of those neighbors and query the conjunction saying their c coordinates agree with the tentative word. A NO puts the tentative word and those c neighbors all at zero remaining lies, and eliminates the rest. Every binary split of this noiseless family is available: exclude just the chosen error positions, which permits every subset not containing the tentative word, up to switching answer names. So NO is resolved in t−1 queries if c+1≤2^(t−1). A YES leaves one unspent word and n−c spent neighbors, valid if n−c+t≤2^(t−1). For t≥1, choose
```
           c = max(0,n+t−2^(t−1)).
```
The invariant gives the first inequality; t≤2^(t−1) gives c≤n. At t=0 the invariant says n=0. This proves the exact budget. In particular four phase bits take seven probes, meeting the volume bound exactly; there is no need to grant parity queries. Add s flagged erasures by retrying, with a matching lower bound by front-loading them.

## Fixed-bank frontier at every degree

Combine [Gauss's exact rank](https://github.com/eliottcassidy2000/math/commit/2a1610dad9f4b01643c2b5c860655af07275c470) with the [pure-child fixed-bank rule](kaczynski_colored_valuation_tree_fixed_bank_and_early_shell_20261212.md). With degree at most Δ≥2, height at most h, noiseless adaptive rank at most D, and distance requirement T=2k+s+1, let F(h,D) be the largest optimal fixed bank. Put F(0,D)=F(h,0)=0. For h≥1 and D≥1:
```
  F(1,D) = min{uT, Δ floor(T/2)+u(T mod 2)},  u=min(D,Δ−1).
  F(h,D) = Σ_(j=0)^(min(Δ,D)−1) F(h−1,D−j),  h≥2.
```
Thus the row generating polynomial/expression for D≥1 evolves by multiplying by 1+x+...+x^(Δ−1). Gauss's binary Pascal diagonal is Δ=2. For fixed D and h→∞ this is a polynomial of degree D−1 with leading coefficient T/(D−1)!.

Proof: if there are r mixed children, the i-th largest child rank is at most D−i+1 by the rank recurrence, and r≤min(Δ,D). If n pure children have largest label group m, then r+n−m≤D. The local fixed-bank charge is no larger than
```
 b_r = min{u_r T, (Δ−r) floor(T/2)+u_r(T mod 2)},
 u_r = min(D−r,max(0,Δ−r−1)).
```
Indeed n≤Δ−r and n−m≤u_r. Equality is attainable by filling the pure slots and making all but u_r the same label, with u_r singleton colors. Choose every mixed child extremally with its cap D−i+1 and height h−1; the chosen caps are decreasing and meet the rank condition regardless of whether actual ranks are smaller (each order statistic only decreases). This proves the maximization over r. At h≥2 an additional allowed mixed child supplies at least T, by a two-leaf example of rank one. The lost b_r is at most T, since each of u_r and (Δ−r) decreases by at most one at a step. Thus take maximal r; then b_r=0. At height one r=0. For the leading polynomial, F(1,1)=T; in the generating function the coefficient of x^(D−1) in (1+x+...+x^(Δ−1))^(h−1) gives leading term h^(D−1)/(D−1)!, and all other initial terms have smaller degree. Compared each displayed recurrence to exhaustive local slot allocation at 6,720 choices of (Δ,T,h,D).

## One extra marked row removes each half-index cyclotomic defect

Continue [Euler's ideal orientation criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797051869789849). Let p≥7, p≡3 mod 4, and let ℓ be a rational prime with multiplicative order (p−1)/2 mod p. For any nonempty proper bank B, suppose a prime P over ℓ divides its cyclotomic sum β=Σ_(x∈B)ζ^x. At least four nonzero shifts h, in at least two opposite-shift pairs, have marked overlap sum γ_h=Σ_x 1_B(x)1_B(x+h)ζ^x not divisible by P. Thus a single extra full row, chosen from either pair, erases this common-ideal orientation defect at *every* depth. If this is the only nonfixed defective pair, the augmented data give uniqueness up to translation by Euler's criterion. The claim is about full rows, not the raw subcube probes above.

Work in the residue field at P, where ζ reduces to a primitive p-th root z. Put b_j=Σ_x 1_B(x)z^(jx). Frobenius makes b_j vanish on the quadratic residues, since b_1=0 and ℓ generates that subgroup. It is nonzero at every nonresidue: vanishing at one would kill the whole other orbit too, and Fourier inversion would make the 0/1 indicator constant. Fourier transforming γ_h in h gives exactly b_j b_(1−j). At j=0,1 this is zero. The nonzero support elsewhere is precisely the j for which both j and 1−j are quadratic nonresidues. Its cardinality is (p+1)/4: expand (1−χ(j))(1−χ(1−j))/4 over j≠0,1, use the two linear sums −1 and the quadratic sum +1. For the latter, the sum of χ(j(j−1)) is −1 by counting pairs y²=j(j−1) via difference of squares; multiplying by χ(−1)=−1 gives +1.

The translates of the vector (γ_h)_h span dimension (p+1)/4 over the residue field, because Fourier diagonalizes the cyclic shift and all p eigenvalues are distinct. Taking that many translates as a basis, their supports must cover all p positions (every position is nonzero on some translate), so |`supp γ`|≥ceil(4p/(p+1))=4. The shift zero is not in support and γ_(−h)=ζ^hγ_h, so these shifts occur in opposite pairs. More generally, for any residue order the defect persists across *every* full row exactly when the modular Fourier support of B has empty intersection with its reflection j↦1−j. This follows directly from the transform and is a finite obstruction criterion, not a general claim of uniquely decoding with one new mark.

## Archive connections

- [Discriminant −23 shifted Gram](https://github.com/eliottcassidy2000/math/commit/34fa6ff2bb346613fec5e5cfc703f13127663306): distinguish individual shift laws from the rank of a full shift family.
- [Apolar base packing](https://github.com/eliottcassidy2000/math/commit/dd749dfc641c6a8865841d7dd1da70634792f3ff): count the support of the entire spectral slice rather than resolving each orbit separately.
- [Three-braid central pullback](https://github.com/eliottcassidy2000/math/commit/e8900f07071e075139abbc524e3e7e320077e784): separate exact fibers from their collapsed shadow, here the one still-unspent neighborhood against the spent branch.
