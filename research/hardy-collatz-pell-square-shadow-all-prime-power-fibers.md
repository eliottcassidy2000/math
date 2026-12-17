# Exact prime-power counts for the linked Pell square read

Extend the [local reflection quotient](https://github.com/eliottcassidy2000/math/blob/c9705995fed01a45065ab7ecbd12fbf472f6e452/research/collatz-pell-square-shadow-reflection-orbits-and-prime-power-collisions.md) from a prime to every prime power p^A, p≥7. The mod-p reflection can **fail to lift at all**: at p=7 it lasts through the first digit and then disappears between the two base phases, while the fixed phases retain extra collisions. No exponent labels are erased in the linked test.

Let V=(5+2√6)², W=(73−28√6)/25, m=ord(V mod p), s=v_p(V^m−1). If W belongs to the mod-p clock let c₀ be its logarithm, f the number of solutions of 2e=c₀ mod m, and r=v_p(V^c₀−W), with c₀ represented in [0,m). Write P=p^max(0,A−s). The full prime-power clock has mP entry slots. The number of distinct values of y_e² is:
```
No mod-p reflection:                    mP
Reflection, r<s and A≤r:                (m+f)/2
Reflection, r<s and A>r:                (m−f)P + f p^max(0,A−s−r)
Reflection, r≥s:                       (m−f)P/2 + f Q(p,max(0,A−2s))
```
Here Q(p,b) is the number of squares modulo p^b, including zero:
```
Q(p,0)=1;
Q(p,b)=1+(1/2) Σ_{0≤2j<b} (p−1)p^(b−2j−1).
```
At the width-84 terminal prime 13,121, direct modular powering gives m=6,561, c₀=1,021, s=1 and f=1, so the counts are 3,281, **43,036,881**, and **564,686,909,041** at exponents 1,2,3. At p=7, (m,s,r,f)=(4,2,1,2), giving 3,4,16 distinct values through the first three powers. The formula was independently checked by direct integer iteration at all 66 prime-power pairs p≤97, p≥7, A=1,2,3.

## Count by marked base phases

The source identity says
```
v_p(y_i²−y_j²)=v_p(V^(i−j)−1)+v_p(V^(i+j)−W).
```
The first summand is zero off its base diagonal and otherwise is s+v_p((i−j)/m), by the odd-prime lifting law. If W is not in the mod-p clock the second is always zero, proving the first case.

If r<s, the reflected summand on its own base reflection is exactly r, since multiplying V^c₀ by (V^m)^k changes it only from digit s onward. For A≤r the entire mod-p reflection remains and P=1. For A>r no two different base phases can share a value. A phase not fixed by reflection has P distinct values; a fixed phase has collision condition s+r+v_p((i−j)/m)≥A, giving the displayed truncated count.

If r≥s, the reflection lifts indefinitely: in one unramified quadratic norm-one coordinate (or one chosen split component), the p-adic logarithm of V^m generates the rank-one norm-one logarithm lattice at digit s. Dividing the logarithm of W/V^c₀ by it gives a unique center c in the profinite phase space Z/m × Z_p. This works because the group is one-dimensional and the logarithm is an isomorphism on principal units at odd p. The reflected summand is zero outside the reflected base phases and within them is s plus the valuation of the centered exponent sum in the base progression coordinate. Nonfixed reflected phases pair bijectively, with P distinct values per pair. A fixed base phase has indices e=e₀+mk; with some k_* in Z_p the two summands together give 2s+v_p(k−l)+v_p(k+l−2k_*). Thus its value classes are in exact bijection with the square classes of (k−k_*)² modulo p^max(0,A−2s) as numeric residues, not merely quadratic residue characters. The exponent bank provides enough digits to reach all of them.

## Restrict a read to one CRT lane without losing its labels

Let the lane be e≡a mod d=d₀p^h, with d₀|m and h≤max(0,A−s). Retain only base phases e₀≡a mod d₀; there are m/d₀. Each has P/p^h index labels. In the liftable case two distinct retained base phases share their value sets only when they are reflected and the actual lift of the reflection preserves the lane, i.e. 2a≡c mod d. In that case cache one numeric set for the pair but keep both exponent lifts. Otherwise they have disjoint sets. For a fixed base phase its coordinate k has a prescribed class k₀ mod p^h. Put ν=v_p(k₀−k_*), using ν≥h as a single case, and b=max(0,A−2s). Its numeric cache size is Q(p,max(0,b−2h)) if ν≥h and p^max(0,b−h−ν) if ν<h. In the latter case, two centered k values in that lane have sum of valuation ν and difference divisible by p^h, which proves the count. In the truncated case above digit r only the fixed base phases need adjustment: replace their factor by p^max(0,A−s−r−h); other phases keep P/p^h and never share between phases.

The count gives a cache and a fiber law for existing linked inverse checks, not an extension beyond width 84, a new Collatz join, or a descent proof.
