# Sharp fixed-center square-sum stars beyond center 2

Fix a positive integer s coprime to 6 and center C=2s². Let H_C(r) be the least height of an induced square-sum subdivided r-star centered at C. Then
```
16r²/9 − O_s(r) ≤ H_C(r) ≤ 16r²/9 + O_s(r² exp(−c(log r·log log r)^(1/3))).
```
Here c can be any sufficiently small absolute constant from the [weighted center-two sieve](https://github.com/eliottcassidy2000/math/blob/74dc3602fe6fcfc772cee9e6962f801f4540efa4/research/square_sum_center_two_weighted_exceptional_character_rate_20261214.md). This retains the fixed center without rescaling all vertex labels: a rescaling by s² would multiply the leading height by s².

## The upper chart depends only on the center residue

Since s is odd, C≡2 mod 16. Use the same root indices t odd or divisible by four, and the same passing odd prime gaps q, as the weighted center-two construction. Only the label placement changes: the port is t²−C and its leaf is C+q(2t+q). For sufficiently large M all selected roots t≥M/L exceed 2s, so ports are positive and distinct from C. Center-port sums are squares and port-leaf sums, including cross-port contacts, are exactly the same as at center 2. Port-port, leaf-leaf, and center-leaf sums have the same forbidden residues modulo 16 as before. Coincidences of ports with leaves are excluded by their residues, and leaf labels remain injective. Thus the full sieve applies without altering its error, with maximum port label at most M² and leaf height o(M²).

## The lower matching uses the actual value, not just its residue

Among the port roots up to M, match each root b≡2 mod 4 to an odd root a using the unique k with b=4k−2s:
```
k even: a=3k+s,  z=5k−s,
k odd:  a=3k−4s, z=5k−4s.
```
In both cases a²+b²−4s²=z², so the corresponding two port labels cannot coexist. The odd partners are distinct within each case by injectivity, and between cases because s and −4s are distinct modulo 3. All but O_s(1) of the displayed pairs have both roots in the allowable range above sqrt(C), avoid t=2s, and stay below M. The discarded endpoints do not affect the asymptotic. This gives M/4−O_s(1) disjoint conflicts and hence at most 3M/4+O_s(1) ports. With M≤sqrt(H_C(r)+C) this proves the lower bound.

So the upper and lower translations require different marks: the residue C mod 16 preserves private leaf construction, while the integer Pythagorean offset s and its residue mod 3 preserve the disjoint conflict matching. This does not classify all fixed centers.
