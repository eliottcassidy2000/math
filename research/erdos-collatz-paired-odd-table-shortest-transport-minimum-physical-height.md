# Shortest shared transport exactly minimizes the larger physical starting height
2026-12-22. A joint time/height refinement of Euler's shortest shared prefix and Kaczynski's named displacement certificates. Collatz remains open.

## Three archive mechanisms
* [Local chronological carry differences, context removal and exact content](https://github.com/eliottcassidy2000/math/commit/4a7883035673b83149b68c3e833be043996d98b4): retain the actual affine carry after taking residues; the extremal carries are obtained by moving all odd letters together.
* [July's Smith staircase as a series chain of parallel bundles](https://github.com/eliottcassidy2000/math/commit/624de75a76cd058a0b422ca8679ea5c4d143ddde): keep an individual transversal choice at each level rather than only the row count. Here the tie-breaking choice is a named inverse arc, and each layer consumes one ternary digit.
* [September two-place Lyapunov rank obstruction](https://github.com/eliottcassidy2000/math/commit/13a203714934ddd2ceb04f9d6267bba51f6bc99d): an arithmetic address is not automatically a physical-height rank; an actual comparison must be proved. Our paired gap provides precisely the extra hypothesis.

Immediate inputs: [Euler's minimum cyclic sweep](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713), [Kaczynski's sharp backward transport budget](https://github.com/eliottcassidy2000/math/commit/b73e0abc226496038f430436d7d5d5074cb5787a). Euler's later all-odd ray picks a free residue; here the physical endpoint pair is fixed.

## Main theorem (both signed rails)
Let s in {+1,-1}, and T_s(x)=x/2 for even x, (3x+s)/2 for odd x. Let 0<x<y be fixed positive endpoints with y-x divisible by 3^h, h>=1. Consider every common *legal* inverse word with exactly h odd inverses; require the same optional terminal-unit constraint for all words. Write L for its total length and X<Y for its two predecessors. Then for any two feasible words with L_1<L_2,
    Y_1 < Y_2.
In particular the shortest transport always minimizes the larger physical predecessor; among tied shortest transports the carry makes an exact secondary choice. The same optimizer also minimizes the smaller predecessor among ties, since Y-X=2^L(y-x)/3^h. It need not minimize the smaller predecessor across different lengths.

Proof. Read the word chronologically in the *forward* direction. With h ones its affine return map is (3^h z+s B)/2^L, where
    B = sum_{i:w_i=1} 2^i 3^(# later ones).
Moving ones as far right as possible maximizes this positive polynomial, so
    0 < B <= 2^(L-h)(3^h-2^h),
and hence B/2^L <= K=(3/2)^h-1. Thus for s=+1,
    2^L(y-K)/3^h <= Y < 2^L y/3^h,
and for s=-1,
    2^L y/3^h < Y <= 2^L(y+K)/3^h.
Since the endpoints are distinct and congruent mod 3^h, y>=3^h+1>2K. If L_2>=L_1+1 then 2(y-K)>y (plus rail), and 2y>y+K (minus rail). The inequalities prove strict separation for every pair of words, independent of their detailed carries. No distribution or asymptotic assumption is used. The terminal-unit restriction only removes candidate words. The carry bounds and the named gap are essential, rather than a comparison of pure residue clocks.

## Lexicographic companion to the shortest cyclic sweep
For each endpoint residue r with j odd inverses still required, store the pair (minimum length L, best carry B). The residue modulus is 3^j or 3^(j+1) according to the boundary constraint. Working backwards, the two inverse operations are E(z)=2z and O(z)=(2z-s)/3, with O legal only when numerator divisible by 3. If the chosen suffix has pair (ell,C), prepending a reverse E produces (ell+1,C); prepending a reverse O produces (ell+1,2^ell+3C). These formulas follow by substituting E or O into (2^ell z-sC)/3^(remaining odd count).
First minimize L, then maximize B on the + rail, minimize B on the - rail. At fixed L this exactly minimizes the larger predecessor and the smaller one too. This is a finite DP because every step of an optimal path decreases the already computed shortest distance by one. It adds an integer carry register to Euler's cyclic min sweep; it does not need an extra physical-input-dependent search. A tie is not merely a duplicate path.

For example on the + rail the endpoints 73 and 316 have h=5. Two length-12 inverse words (written in reverse traversal order) are 010000011101 and 000110001011. They give starts (1225,5321) and (1227,5323). Both have equal time and the same gap 4096, but only the former minimizes larger height. The reversed chronological words are 101110000010 and 110100011000 respectively.

## Endpoint-height barrier, and its limit
For fixed endpoints, minimizing the larger start decides whether *any* h-odd shared prefix has larger start <= y, not just whether time is optimal. On + rail, if 2^L<=3^h this comparison holds automatically; if L>=1+log_2(3^h) then no word at that length can do so. When 2^L is between 3^h and 2*3^h use the exact carry. This is an endpoint test only. Neither its success nor its failure certifies an internal first hit or an unbounded orbit. Kaczynski's multiplier ballot must still be checked on the selected paths; if necessary it can filter the admissible family, within which the strict length separation continues to hold.

## Exact replay
Enumerated both signs, h=1,...,6, x=1,...,150 prime to 3, y=x+3^h. Breadth-first reverse traversal until shortest length plus four (terminal when h odd steps reached). In 1,200 paired fixtures the scan retained 9,793 feasible words, 26 fixtures had multiple shortest words; every longer retained word had a strictly higher larger predecessor than every shortest one. Maximum shortest length 16. The theorem is not conditional on the finite replay.

```
for s in (1,-1):
 for h in range(1,7):
  for x in range(1,151):
   if x%3==0: continue
   y=x+3**h
   frontier=[(x,y,0,"")]; best=None; accepted=[]
   for L in range(31):
    next=[]
    for a,b,j,w in frontier:
     if j==h:
      accepted.append((L,a,b,w))
      if best is None: best=L
      continue
     next.append((2*a,2*b,j,w+"0"))
     if (2*a-s)%3==0:
      next.append(((2*a-s)//3,(2*b-s)//3,j+1,w+"1"))
    if best is not None and L==best+4: break
    frontier=next
   shortest=[z for z in accepted if z[0]==best]
   longer=[z for z in accepted if z[0]>best]
   assert all(a[2]<b[2] for a in shortest for b in longer)
```
Reverse legal operations preserve positivity (a positive plus inverse odd requires current z>=2; minus needs current z>=1). Both endpoints have identical odd legality until h inverses have consumed their guaranteed congruence. Extra even inverses after reaching h are never needed for optimal height or a terminal-unit property (doubling preserves divisibility by 3). This justifies stopping those branches in the replay; the theorem itself applies to arbitrary common words including extra evens.

## Uniform paired version of Riemann's entropy obstruction

Riemann counted the unit residue addresses admitting h odd inverses within the critical multiplier budget. The physical-pair theorem makes the bound uniform even for the *smallest* representatives of every distinct pair. If Y<=y is possible on the plus rail, then
    L <= h log_2 3 + log_2(y/(y-K))
      <= h log_2 3 - log_2(1-2^(-h)),
using y>=3^h+1 and K=(3/2)^h-1. On the minus rail the second term is unnecessary. Thus even with affine carry, length budget floor(h log_2 3)+1 suffices for the upper counting estimate (for h=1 the displayed strict bound is < critical+1). Delete terminal extra evens, which never help the height comparison. A chronological word with h ones and last reverse letter odd is equivalent to h positive reverse block lengths with total <=L, and there are binom(L,h) such words. Each word fixes exactly one unit residue mod 3^h because the coefficient 2^L is invertible and 2^L y=sB mod 3^h; its residue is a unit since the term for the last chronological one is a power of two. Hence the fraction of unit classes admitting ANY distinct pair with a non-increasing reverse endpoint height is at most
    (3/2) binom(floor(h log_2 3)+1,h)/3^h
    = O(h^(-1/2) exp(-c h)),
where c=log 3 - alpha log alpha +(alpha-1)log(alpha-1)>0 and alpha=log_2 3. This strengthens the sufficiently-large-representative statement: every pair in every excluded class fails, not only those beyond a height cutoff. No assertion follows about single endpoints with no distinct paired gap, or about first-hit paths of other odd depths.
