# The Pollock vertical law has a three-target resonance invisible in every pair

2026-12-10. Extends [the one-target genus-13 law](../heraclitus_pollock_ternary_vertical_frobenius_20261210.md). For every p>7, all pairs of distinct target residues have the independent limiting law to O(p^−1/2), uniformly over their shift. But for primes with √(1/243) in F_p, the three targets t,t−2a,t−4a, a²=1/243, obey a nontrivial joint sign constraint, and their squared density coefficients have a third mixed centered moment of 16χ_p(−3)+O(p^−1/2). This is a local vertical calculation, not a representation theorem.

## A branch graph reads the entire Galois dependence

Write A(t)=1−243t² and D(t)=1−27t². For each shift h use the two cubics
```
f_(t−h)=X³−X−6(t−h),
g_(t−h)=Y³−12Y+972(t−h)²−20.
```
Their discriminants are 4A(t−h) and −3·36² A(t−h)D(t−h) respectively.
Over the geometric constant field each splitting group is S3, by the same integral-root and degree argument as in the single-target proof.
The elementary quadratic labels A,D may be read as undirected edges
```
h−a ↔ h+a,      h−3a ↔ h+3a
```
on their union of branch points over the algebraic closure. A product of edge labels is a geometric square exactly when every vertex has even degree in that edge set. The sign rank is therefore the binary incidence rank of the graph: number of vertices minus number of components. For the actual finite-field signs use the leading coefficient square class as well, and the −3 factor in the g discriminant.

There are no additional cubic relations. Let G be the geometric splitting group of all shifted cubics, N its intersection with the product of their A3 subgroups, and Δ its sign image. The subgroup N projects onto each A3, since the commutator subgroup of G does. It is a vector space over F3. Conjugation by Δ acts on each coordinate by that cubic's discriminant character. These characters are pairwise different: f has a two-point finite branch set, g has four, and within either family two distinct translates cannot have the same set (a nonzero additive translation has orbit size p>4). The 2-group Δ has order invertible in F3. Character idempotents therefore separate every coordinate, and the projecting submodule N is the full product of the A3's. Thus G is exactly the inverse image of the branch-graph sign subgroup, rather than merely a pairwise-disjoint collection of covers.

For a bounded number of shifts the cover has bounded genus uniformly in p:
at every finite branch point tame inertia has order two, and at infinity it has order three, as in the one-target proof. The finite-field Frobenius distribution is uniform to O(p^−1/2) on its arithmetic sign coset and conditionally independent in the A3 coordinates. This follows by the same twisting and Weil argument as the one-target case, with the arithmetic Frobenius coset if the constants extend. The graph determines that coset via the square constants of its cycle products. For any fixed distinct integer shifts, all branch coincidences are absent outside a finite set of primes: a≠0 is irrational over Q, so a nonzero integer difference is not a multiple of a. Thus fixed integer shifts have full finite-dimensional independence in the vertical limit.

## Pairs versus a resonant triple

Normalize branch positions so one chart's two edges are (0,1) and (−1,2), in units of 2a. For any two distinct translates the four edges form a forest. If there is an intersection, the displacement in these units is one of ±1,±2,±3; the three positive displacements give a tree, two path components, or three path components respectively (exclude characteristic ≤7 so sites do not wrap together). Otherwise the edges are disjoint. Hence the four signs are independent even when two branch sets meet, and so are the two density coefficients in the limiting law.

For the three successive charts at steps 0,1,2 the six edges occupy the six positions −1,0,1,2,3,4. The unique cycle consists of the three inner edges and the middle outer edge:
```
(0,1), (1,2), (2,3), (0,3).
```
Write a_i=χ(A(t−2ia)) for the sign of f, and b_i=χ(−3)χ(A D)(t−2ia) for the sign of g. The cycle yields exactly
```
a_0 a_2 b_1 = χ(−3).
```
Indeed the product of the three A's and the middle D has all even multiplicities and square leading coefficient (243³·27). The five remaining sign degrees are uniform. The geometric cover has order 3⁶·2⁵=23,328 and genus 19,441 by Riemann–Hurwitz (six finite involution branch points and one order-three point at infinity).

## A low mixed moment that sees it

Let B_i be the one-target local coefficient, written 2U_i+a_i V_i where U_i,V_i are their fixed-point counts minus one. Conditional on a cubic sign s, the character value is identically zero for s=−1; for s=+1 it is 2 with probability 1/3 and −1 with probability 2/3. Thus
```
E[B_i | signs]=0,
E[B_i²−5 | signs]=4a_i+b_i.
```
Conditional independence of all six cubic coordinates now gives, averaging over good t,
```
E[(B_0²−5)(B_1²−5)(B_2²−5)]
 = E[(4a_0+b_0)(4a_1+b_1)(4a_2+b_2)] + O(p^−1/2)
 = 16χ(−3) + O(p^−1/2).
```
Only the product a_0 b_1 a_2 survives the uniform affine sign average. This exhibits a genuine three-target dependence that every one-target and two-target statistic misses to the same asymptotic accuracy. The shifts here are chosen from the prime's branch spacing; this does not contradict independence for fixed integer shifts.

## Finite controls

[Replay](replay.js) counts both cubic root functions across four primes and
checks the signed relation at **every** unbranched target. For p=10009 the
pair and triple sums of the centered squares are 2488 and 211634 over
10003 targets. For p=10007 they are −3146 and −164783 over 10001 targets.
Their normalized mixed third moments have opposite signs, as the coset
law predicts. These are finite controls, not a replacement for the
geometric uniformity bound.

## Entire resonant runs: an exact ternary sign rule and a 2/3 ceiling

For k≥2 consecutive charts at the resonant step 2a (assume p>max(7,k+3)
so the branch vertices do not wrap), the branch graph is connected on
k+3 vertices −1 through k+1. Its 2k edges have cycle rank k−2.
An independent cycle basis consists of the middle outer edge in each
interior chart and the three inner edges it spans, because each basis
cycle contains a different outer edge. Thus all arithmetic sign
constraints are exactly
```
b_i = χ(−3) a_(i−1) a_(i+1),      1≤i≤k−2.
```
The k inner signs and the two boundary outer signs are free. In particular
the geometric degree is 4·18^k and the genus is 1+18^k(3k+1)/3. Independence
of the cubic even parts is as before.

For χ(−3)=+1, a whole run can attain either one-target extreme
B_i=6 or B_i=−3 at every site. These events require all signs positive.
Their limiting densities are respectively (1/4)·18^(−k) and
(1/4)·(2/9)^k: conditional on even signs the first needs two identities
per position (probability 1/9) and the second two 3-cycles (probability
4/9); the sign reading costs 2^(−k−2). These are much larger than
multiplying the independent single-target densities when k grows.

For χ(−3)=−1, either extreme still needs a_i=b_i=+1, but an interior
eligible plus sign must have exactly one adjacent minus sign.
If z inner signs in the full k-word are minus, there are at most 2z+2
eligible sites (including the two boundaries) and at most k−z.
The largest possible number is consequently ceil(2k/3), attained by the
prefix of the repeating sign pattern ++−, with free boundary b signs
chosen positive. All eligible sites may take either desired extreme
independently through their even cubic types. Thus the negative
arithmetic twist caps the fraction of synchronized extremes at 2/3
as the run grows, while the positive twist permits unanimity.
These are exact allowed patterns in the sign-coset model; for each fixed
k the vertical Chebotarev estimate realizes every such pattern at
sufficiently large good primes of the corresponding sign.
