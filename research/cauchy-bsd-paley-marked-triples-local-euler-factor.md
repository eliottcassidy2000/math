# A marked Paley tournament reads an elliptic Euler factor

The [December 19 BSD preprint](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026), linked in [AlphaXiv](https://www.alphaxiv.org/pdf/2612.birch-and-swinnerton-dyer-rank-conjecture), claims rank equality over Q. This note does not audit that proof. It gives an elementary tournament dictionary on the **local L-function side**, together with an exact ensemble check and a rank-information obstruction.

Let p≡3 mod 4 be prime. Direct x→y in the Paley tournament on F_p if y−x is a nonzero square. Mark three distinct vertices a,b,c and put E:y²=(x−a)(x−b)(x−c). Let O and I be the counts of vertices dominated by all three or dominating all three, respectively. Let t=1 when the three marked vertices are transitive and t=0 when they are cyclic. Then the Frobenius trace is
\[
a_p=4(I-O)=p-3-4t-8O.
\]
Thus the marked tournament recovers the local Euler denominator 1−a_p T+pT². It needs the common-neighbor count: the induced three-vertex tournament by itself does not suffice.

## Proof and a sharp test of what survives

Write χ for the quadratic character with χ(0)=0. For x outside the marked triple the signed parity of its three incident arrows is χ(x−a)χ(x−b)χ(x−c). The three removed x values already give zero. Point counting gives a_p as the negative sum of that parity. The Paley tournament has outdegree (p−1)/2 and each pair has (p−3)/4 common out-neighbors, by the character identity Σ_x χ((x−a)(x−b))=−1. On the unmarked set the sum of the three outdegrees from the marks is 3(p−3)/2. The sum of pair common-out counts is 3(p−3)/4−t, since a marked common target exists exactly when the triple is transitive. Expanding the parity as a product of (2×out-indicator−1) gives a_p=p−3−4t−8O. Reversing arrows interchanges I and O and negates the trace, giving the other expression. Over F_p this is exactly the trace flip under a nonsquare quadratic twist.

Over F_19 the marked triples (0,1,5) and (0,1,6) have identical labeled transitive arrows. Their common-out counts are 1 and 2, hence traces +4 and −4, respectively. In particular the triple type alone gives the trace modulo 8 but not the factor. The exact step within a fixed triple type is a change of 8 in trace for a unit change in the common-out count.

## Exact second moment across marked triples

Over ordered distinct triples, E[a_p]=0 (multiplying all marks by a nonsquare negates the trace) and
\[
E[a_p^2]=p-3/(p-2).
\]
Indeed expand the square of the trace sum over x,y. For x=y its summed contribution over triples equals p(p−1)(p−2)(p−3). For x≠y put w(u)=χ((x−u)(y−u)), with first three power sums −1,p−2,−1. The sum of w(a)w(b)w(c) over ordered distinct a,b,c is (Σw)^3−3(Σw)(Σw²)+2Σw³=3(p−3). Summing the p(p−1) off-diagonal pairs and dividing by the number of ordered triples gives the formula. Thus the natural scale sqrt(p) comes from the exact marked-neighborhood statistic, not from assuming independent tournament arrows.

## What this does not recover

This ordinary Paley tournament construction treats odd primes p≡3 mod 4 where the cubic splits with distinct roots; it is not the whole Euler product. The missing information is real: for all curves E_d:y²=x³−d²x, at good primes p≡3 mod4 the trace is zero because x and −x cancel in the character sum. Yet E_1 has rank zero and E_5 has positive rank (equivalently 1 is not a congruent number and 5 is; one area-5 triangle has sides 3/2,20/3,41/6). So even at every jointly good prime of this congruence type the local trace data here do not distinguish those ranks. The BSD bridge is the named local Euler factor, not an inference that sparse local factors determine central vanishing.

For the project dictionary, the [marked matrix halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) is the relevant comparison: preserve *which three rows* are read into the common outside column, not just the induced minor. It complements the [Fano triple tournament count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md), where retaining the specified triples also matters.
