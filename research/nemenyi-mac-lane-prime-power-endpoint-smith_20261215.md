# Prime-power Neményi samples have an extra endpoint digit before the full turn

Start with [one Neményi stress and its marked pentagon](https://github.com/eliottcassidy2000/math/blob/3aa8a5115605e214d4c524ee5b0a692b6043aa47/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md), and the [prime conductor transport](https://github.com/eliottcassidy2000/math/blob/3aa8a5115605e214d4c524ee5b0a692b6043aa47/05-knowledge/results/golden_quintic_ramified_transport_20261209/README.md). The isothermal field is unchanged: on y=1 its pressure samples obey the recurrence with trace 2; on the unit circle its normalized deviator is z and the real samples at angle step 2π/ℓ^s obey the trace-α recurrence for α=ζ+ζ^−1. ℓ is odd prime and ζ has order ℓ^s. The continuum field does not itself identify the arithmetic branches. The conductor is a stated comparison of their sample recurrences.

**PROVED.** For a 25-fold angular sample and a block of just **five** steps, the endpoints still determine the adjacent sample over Q on both branches. But over the glued integral chart the endpoint map has a nonunit quotient **Z/25 ⊕ Z/5**. On the two normalized branches separately it has only **(Z/5)³**. The finite groups have the same order, but gluing promotes one relation to an extra digit. The marked Mac Lane pentagon continues to commute; it is passage from states to endpoints, not reassociation, that loses this digit.

## 1. Local chart and the exact endpoint map

Put R=Z_ℓ and O=R[α]. Its uniformizer is π=2−α: in the cyclotomic field (1−ζ)(1−ζ^−1) has valuation 2 in units of 1−ζ, hence π has valuation 1 in the degree e=ℓ^(s−1)(ℓ−1)/2 real subfield. Its minimal polynomial up to a sign change is Eisenstein: all its conjugates have positive valuation and their product is Φ_(ℓ^s)(1)=ℓ. In particular O/π=F_ℓ and v_π(ℓ)=e. The gluing ring B is the fiber product R ×_(F_ℓ) O, with x=(2,α). Equivalently B=R[x]/((x−2)f(x)), where f is the real cyclotomic polynomial and f(2)=ℓ. The equivalence follows by evaluation and polynomial division, since every pair in the fiber product has matching residue at x=2 and adding a multiple of f changes only the first coordinate by a multiple of ℓ.

For u_(j+1)=x u_j−u_(j−1), set C_0=0,C_1=1,C_(m+1)=x C_m−C_(m−1). Then (u_0,u_1)↦(u_0,u_m) is equivalent by unimodular operations to diag(1,C_m). Thus only multiplication by C_m matters. On the branches its values are m and
```
η = (ζ^m−ζ^−m)/(ζ−ζ^−1).
```
If a=v_ℓ(m)=0, the glued element is a unit. If 1≤a<s, the standard cyclotomic valuations give v_π(η)=w=(ℓ^a−1)/2, with 1≤w<e. Indeed 1−ζ^m has valuation ℓ^a in 1−ζ units (1−ζ^m is a uniformizer of the lower primitive cyclotomic field); replacing it by 1−ζ^(2m) does not change this for odd ℓ, and the denominator has valuation one. Then divide the resulting value by two to normalize to π.

## 2. The extra digit is the off-diagonal glue

Use the additive decomposition B=R·(1,1) ⊕ (0,π O). Multiplication by C_m=(m,η) in that frame sends
```
(r,y) → (m r, (η−m)r + η y).
```
The quotient of the lower module by η is πO/ηπO ≅ (Z/ℓ)^w, since w<e. The class of η−m in it is nonzero: it has exact valuation w, because ae>w, while ηπO has valuation w+1. Thus the one top generator has its ℓ^a multiple equal to a nonzero element of the lower elementary group. Choosing this element as one basis vector gives the cokernel
```
Z/ℓ^(a+1) ⊕ (Z/ℓ)^(w−1)        (1≤a<s).
```
The branchwise answer instead is Z/ℓ^a ⊕ (Z/ℓ)^w. This proves the 25-fold example with ℓ=5,s=2,a=1,w=2. Modulo ℓ^k in the glued chart, each admissible pair of endpoints leaves exactly ℓ^(min(k,a+1)+w−1) adjacent-sample lifts; at five steps on the 25-fold chart this is 25 at depth one and 125 at every depth at least two.

For completeness, if a≥s then η=0, m/ℓ is integral, and C_m=(m/ℓ)f. Multiplication by f is the pressure evaluation R→B into a primitive line, because f is monic of degree e in the free basis of B and (x−2)f=0. Its cokernel after scaling has e free slots and one order-ℓ^(a−1) slot (trivial when a=1). Hence at depth k a consistent endpoint pair has ℓ^(ek+min(k,a−1)) adjacent-sample lifts. This includes the familiar five-step singularity at s=1, but separates it from the nonsingular-over-Q five-step loss at s=2.

A finite check at ℓ=5,s=2 uses \(f_{25}(x)=D_5(x)^2+D_5(x)-1\), \(D_5=x^5-5x^3+5x\), and \(C_5=x^4-3x^2+1\). Multiplication by the last polynomial in the eleven-coordinate basis modulo \((x-2)f_{25}\) has valuation list \((0,0,0,0,0,0,0,0,0,1,2)\) by elimination mod 125, independently replaying the two nonunit slots.

## 3. What the pentagon preserves

For four consecutive positive step blocks, any bracketing is canonically the same tuple of five marked boundary states, each state an adjacent pair of samples. The associators are rebracketings of that tuple and both Mac Lane paths agree over B and at every depth. Endpoint-only compression cannot in general be inverted at an intermediate node: within a 25-fold sample, grouping lengths 1 and 4 already creates the defective five-step block above, well before the whole 25-step turn. To restore the state, carry one extra actual sample u_j at any interior index j not divisible by ℓ: C_j is a unit, so from u_0 and u_j one solves uniquely for u_1 and thus all boundary states. This prescription uses the observed local recurrence rather than a chosen inverse of a nonunit. The rank and cokernel quantify the hidden state; the physical Airy stress, the order of the angular sample, and the categorical coherence identity are separate.

This is an integral transport comparison built from an explicit known stress field. It is not a new general theorem of elasticity, a proof of a Chan–Pak assertion, or a construction of an absolute shtuka.
