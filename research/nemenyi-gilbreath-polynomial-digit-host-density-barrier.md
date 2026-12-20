# Polynomial-digit Gilbreath hosts have zero parameter density

The [parabola barrier](https://github.com/eliottcassidy2000/math/blob/d84fcbe9022fd7d0cc207844a89642ad9921b085/research/euler-gilbreath-parabolic-host-density-barrier.md) extends to every fixed moment degree. The extra step is choosing a block on which signs do not switch before the two equal entries appear. For a cubic chart seven terms suffice, and six do not suffice for the underlying polynomial lemma even when all five-subsets, not just consecutive ones, are tested.

Let q≥2, let P₂,…,P_d be integer polynomials of degree at most d, and let h(t)=A t+Σ_j A_j[P_j(t)]_q, with canonical residues and fixed integer weights chosen so h is strictly increasing on the parameter interval [0,N), N≤q. The weights may depend on q. A (d+2)-universal subset S has the property that every d+2 marks from h(S) yield an absolute-difference triangle of positive, pairwise distinct entries, starting at the nearest-neighbor gaps. For fixed d≥2, necessarily |S|=o(q). The argument also works for any fixed number J of polynomial digits, not necessarily d−1, replacing the color count below by 2^(dJ).

## Removing modular carries

Color a parameter by the bin of every polynomial digit, dividing [0,q) into 2^d half-open equal bins. On a monochromatic parameter progression the (d+1)-st signed difference of each digit is zero mod q. Its positive and negative coefficient masses are both 2^d, so the common bin makes its absolute value strictly less than q. It is therefore zero as an integer. Thus on any such progression of length at least d+2 the *integer* sequence h(t) agrees with a real polynomial f(i) of degree ≤d in the progression index i: interpolate the first d+1 values and use the exact difference recurrence. This does not yet identify a repeated absolute-difference entry.

## Sign-safe block

For r=2,…,d−1 the nonzero polynomials Δ^r f have altogether at most R=(d−1)(d−2)/2 real roots. Take L=(d+2)(R+1) and partition an L-term run into R+1 disjoint blocks of length d+2. At least one block has no root of any of those nonzero polynomials in its closed index interval. On that block the gaps are Δf>0 by the monotone chart. The next rows agree with |Δ^r f| up to r=d by induction: a fixed sign at the previous stage pulls out of its signed difference. If some Δ^r f is the zero polynomial, take the first such r and the same induction gives a zero entry. Otherwise the row |Δ^d f| has two equal entries, since Δ^d f is constant and there are d+2 points. Consequently |S|≤2^(dJ) r_L(N), where r_L is the maximum size of an L-term-progression-free subset of [0,N). By [Szemerédi's theorem](https://doi.org/10.4064/aa-27-1-199-245) this is o(q) even if N depends on q, since r_L is nondecreasing and N≤q.

For d=2 use L=4. For d=3 there is a better exact length: on seven sites the five second differences of f form an arithmetic progression. If one vanishes, a five-site block containing it has a zero. Otherwise three consecutive second differences have the same sign, so their next two absolute differences agree. For the standard square-and-cube digits, this gives |S|≤64 r₇(N).

Six cubic values can pass *all* five-point boards. Use f(i)=−6i³+37i²+34i, i=0,…,5, which gives (0,65,168,273,344,345). The six boards, in order of the omitted point, are:
```
103 105  71  1   2  34 70  32  36 4
168 105  71  1  63  34 70  29  36 7
 65 208  71  1 143 137 70   6  67 61
 65 103 176  1  38  73 175 35 102 67
 65 103 105 72  38   2 33  36  31 5
 65 103 105 71  38   2 34  36  32 4
```
Each line lists all ten entries, row by row. This shows the seven-site threshold is sharp for monotone cubic sequences, not that the 64 colors are optimal for a particular digit chart.

## Scope and replay

This rules out positive density within fixed polynomial residue-digit models, including before restricting to a prime translate. It does not determine the least span of an unrestricted universal host, and does not give a restriction on the leading 1 in the actual consecutive-prime triangle. The root ledger is a signed version of the [hidden-interaction mechanism](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): exact joint information on the integer chart does not become an unsigned statement until the comparison signs are controlled.

Exact replay: enumerate (a,b,c) in [-10,10]³ and the seven values 300i+a i³+b i²+ci. For each of the 6,098 strictly increasing lists, test the three consecutive five-point blocks. A block with a zero or repeat was found in each case; the earliest was the first block in 6,014 cases, the second in the remaining 84. The analytic proof covers all real monotone cubics.
