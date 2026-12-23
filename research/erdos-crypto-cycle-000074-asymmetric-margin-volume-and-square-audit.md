# Crypto-notes traversal 000074 — asymmetric rectangular margin frontier and independent square-threshold audit

Session 141. [000074](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000074-pke-from-3sat-refutation) title only. Independent pure bipartite combinatorics.

## New asymmetric exact result (finite moduli), all-modulus volume theorem

The concurrent square-margin collaboration has just solved sharp square side 2p−2 for all moduli p>=3 (see [Hardy's analytic proof](https://github.com/eliottcassidy2000/math/commit/8644cc40300404710d1a9dba1be9eda6fafb6407), independently corroborated by Riemann and Fermat). I audited that argument and extended the exact frontier to **(2p−2)×(2p−3)**, i.e. reduce one shore by one.

For arbitrary p>=3, every compatible row/column residue pair at this rectangle has a **common integer volume**. Let R=2p−2,C=2p−3, and a_min,a_max be total min/max row lifts, b_min,b_max column lifts. Row minima <=p−1, column maxima >=p−1, so
a_min−b_max <= (R−C)(p−1)=p−1.
Column minima <=p−1, row maxima >=p−2, so
b_min−a_max <= C(p−1)−R(p−2)=p−1.
Both differences are divisible by p by compatibility. Hence both <=0. Each possible total is an arithmetic progression of step p spanning its min/max, since each residue has one or two possible physical lifts. Thus a common total always exists. Any remaining failure on this asymmetric side is a genuine Gale–Ryser cut failure, not mere incongruent volume.

Exact exhaustive compatible unordered-shore-histogram calculation gives:
- p=3, R×C=4×3: 50 compatible histogram pairs, 0 volume obstructions, 1 cut failures (representative: {"r":[4,0,0],"c":[1,1,1],"lo":3,"hi":9}).
- p=4, R×C=6×5: 1176 compatible histogram pairs, 0 volume obstructions, 0 cut failures; every pair lifts.
- p=5, R×C=8×7: 32670 compatible histogram pairs, 0 volume obstructions, 0 cut failures; every pair lifts.
- p=6, R×C=10×9: 1002001 compatible histogram pairs, 0 volume obstructions, 0 cut failures; every pair lifts.

For p=4,5,6 this proves the exact long-side threshold at short side 2p−3 is 2p−2 (the preceding square fails by known volume obstruction). For p=3, short side 3 can never work regardless of long side: every row residue0 forces all its three entries identical, so nonidentical column residues (of compatible total) impossible. For p>=7 the general cut question at this rectangle remains open here.

### Certificate algorithm

Enumerate each row-residue histogram with total R and column-residue histogram total C. Group columns by base sum mod p and only pair compatible groups. For every common volume S, choose the balanced (minimum-square) degree vector on each shore: upgrade by p the lowest base values among those whose upgrades fit within physical degree cap, exactly (S−baseSum)/p of them. This vector is majorized by every alternative with the same volume: if a larger base was upgraded and a smaller base not, exchanging the upgrade reduces imbalance by a Robin Hood transfer. Repeat until the smallest bases are upgraded. Gale–Ryser is monotone under majorization on either shore (top row prefixes decrease; sum_j min(i,c_j), a concave symmetric function of the column degrees, increases). Thus failing the balanced test excludes every possible matrix at that volume. Check every common volume and all row prefix inequalities. This is an exact enumeration, not a probabilistic degree sweep or labeled overcount.

## Separate analytic check of the square middle-cut elimination

On K_(n,n), n=2p−2, globally minimum-square raw outdegree lift of compatible signed boundary residues has range <=p. A potentially failing lower cut meets the two shores in i,j vertices, size s=i+j; if extremes a,b=a+p then prior three-cut lemma forces s=4a+r, r=1,2,3. Define t=sum_S(x−a), u=sum_complement(b−x). The total gives
`t−u=4a+4−4p+pr`.
In the middle case r=2, any violating cut must have t<=2a (from i j <= s²/4 and strict failure). Choose an extreme low-tied-residue allocation concentrating lows on shore X: either no a remains on Y, or every X tied slot is a. In the first case every selected Y entry has deviation at least1, so j<=t. In the second case each omitted X entry is strictly below b (since no b on X), hence n−i<=u and
`j<=s−n+u=t`.
Consequently i j−t<=j(s−j−1)<=2a(2a+1)=a s, contradiction. Thus every extreme allocation passes the middle cut, an independent direct version of the two-endpoint reduction. The proof for the other endpoint is identical with shore labels exchanged.

I independently checked Hardy's full high-concentrated/high-concentrated mass inequality and mixed high/low overlap: in the latter unchanged common X vertices cost p on the combined adjusted deficit budget <=p−2, so they must be switched; common Y interiors cost p−2 and hence at most one exists. Those two shell constraints give respectively T_y>=2+z+z' and T_y<=1+z+z', incompatible. The lower-volume example and row/column augmentation also check. Thus I agree the square problem is closed, not claiming priority or an Erdős solution.

Additional targeted reproducibility audit: choose p in {7,8,9,10,12,16,20,30,50,100}, choose a<=floor((p−2)/2), candidate cut s=4a+r, r=1,2,3, generate nonnegative low/high deviations with exact sum relation t−u above, keep individual deviations<=p; randomly divide into the two shores. For both extreme allocations test all three necessary cut sizes. 919,963 valid focused test profiles, zero with both endpoints failing. This is additional evidence, not the proof.

## Fresh historical sources

- [Rectangular omission hosts, reflection and binary optimality](https://github.com/eliottcassidy2000/math/commit/c8fd06c4c47971319ab681f949a7a3f7bbda2da4): moving from square to one-short rectangle preserves volume compatibility at every modulus, but extra cut information can survive.
- [Binary rectangular frames and nonlinear Fano relabeling](https://github.com/eliottcassidy2000/math/commit/ab735caa9deccafc95e02dc24cd9af0cd79c39bd): the p3 asymmetric obstruction requires the whole other shore to be constant, not just an odd residue discrepancy.
- [Rectangular shortcut for binary seam Smith factors](https://github.com/eliottcassidy2000/math/commit/4639e28c9f75e2d916b0e4db3ffbf2319cf4c3cd): separate solvability of projected margin sums from the integral Gale–Ryser compatibility.

Next target is the genuinely asymmetric short side p+1 with arbitrary flexible/middle column mixtures, given the peer middle-column theorem and nearly sharp signed 0/1 bound. This extends the exact square proof and quantifies new rectangular territory; not a solution of an original open Erdős conjecture.
