# Exact erasure distance of the named Paley trace menu

Extend [Erdős's mixed-cubic subset construction](https://github.com/eliottcassidy2000/math/blob/b41c124da6/research/erdos-paley-mixed-cubic-subset-twist-and-trace-menu.md). Let p≡3 mod 4 be prime, h=(p−1)/2, and χ the quadratic character, with χ(0)=0. A subset S of prescribed size k, 1≤k≤p−1, has named menu A_S(r)=Σ_(x∈S)χ(x−r). On the mixed-root elliptic subsets this is minus one half of the point-count trace. Keep the field labels fixed.

**Exact distance.** Distinct k-subsets disagree at at least h+2 named roots, and a single-element replacement attains equality for every k. Thus h+1 known erasures and no errors are always tolerable, but h+2 known erasures can conceal a replacement. Equivalently every h named roots determine the subset; some h−1 named roots do not. In the mixed error/erasure model the exact worst-case guarantee for all k-subsets is 2t+e≤h+1 (in particular it permits h+1 erasures, not just h).

To see this, reduce the menu difference modulo p and write it as the polynomial
```
P(R) = Σ_x (1_S(x)−1_T(x))(x−R)^h.
```
Equal size cancels degree h, so deg P≤h−1. Every integer menu value lies in [−min(k,p−k),min(k,p−k)] because the full character sum is zero. This interval has at most p integers, so residues uniquely determine the reports. If P is the zero polynomial the integer menus coincide, and CᵀC=pI−J for C_(r,x)=χ(x−r) implies S=T. Hence at most h−1 equal coordinates. For a one-element exchange x↔y, the endpoints both disagree; among the other p−2 roots the character product sums to −1, so (p−1)/2 more disagree. The exact error/erasure bound follows by erasing disagreeing sites first and splitting remaining disagreements between two competing words. In particular the sharp statement for erasures alone is **h+1**, with failure possible at **h+2**; the sharp number of clean named reads is **h**.

Computationally this embeds the full menu in a Reed–Solomon evaluation code: recover P_S of degree at most h from noisy nonerased reports with known degree-h coefficient (or subtract this coefficient first). Recover the uniquely lifted integer menu, then 1_S=(k/p)·1+CᵀA_S/p. No blind search over subsets is required.

**What the centroid buys.** For the actual mixed-root family S(m,D)={x:(x−m)^2−D is a nonzero square}, with D nonsquare, Erdős's second moment gives Σ_S x=k m and Σ_S(x−m)^2=−D/4 over F_p for p>3. For common m and different D, the degree h−1 term also cancels and the degree h−2 term is nonzero (since the second moment changes and binom(h,2)≠0). Their trace menus differ at at least h+3 named roots. Moreover both menus vanish at m and are odd across m, so one can read h representative roots from the pairs {m−u,m+u}; these shortened menus have distance at least (h+3)/2. The unrestricted one-swap sharpness does not assert sharpness in this smaller elliptic family.

Exact integer replay checked all 2,952 exchanges across p=3,7,11,19,23,31,43,47 and all 672 same-centroid distinct nonsquare pairs (translation reduces every centroid to zero). This decodes a local Euler-factor menu, not the global BSD rank.
