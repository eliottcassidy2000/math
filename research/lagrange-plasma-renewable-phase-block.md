# A renewable eight-digit block lifts the mixed-tail phase dimension above .84424

The earlier mixed-tail phase bank has residues q=9^g=Z/(u B S) mod 8^i, where t=8/9, S and Z have respective alphabets {5,7} and {-1,0,1}, and c_0=7, z_0=1 for u=3. See [the phase proof](https://github.com/eliottcassidy2000/math/blob/7a9cc5f2c58f5864bada51cbbc40d28c23d37d8a/research/lagrange-plasma-mixed-tail-phase-dimension.md).

**Renewability lemma.** Pin any admissible prefix of length r with k=Z/S mod 8^r. For every descendant of length i>=r with any chosen representative (S,Z), extend it by r digits. Writing them U,V, the new numerator and denominator are Z+t^i V and S+t^i U. Because 2i>=i+r, modulo 8^(i+r) their quotient Z/S changes by exactly
```
   (t^i/S)·(V-kU).
```
The fixed unit uB does not affect the branch count. The lower r digits of Z/S are still k in every descendant. The number of distinct extensions from the chosen representative is therefore the same integer N_r(k) at every rung: the count of V−kU mod 8^r over all r-letter words. Every resulting child has its own actual representative, so we can reapply the same operation without requiring that ambiguous witnesses agree. By assigning equal mass among N_r(k) distinct children on each scale 8^r, we obtain a subtree of dimension log_(8^r) N_r(k).

**Eight-digit witness.** Take c=(7,5,5,7,7,5,5,5), z=(1,0,1,0,1,0,1,-1). Modulo 8^8, (S,Z)=(12698671,1850433), giving k=2308751. The exact count is N_8(k)=1257237, so the whole phase bank has dimension at least 0.84424271688. The same result holds for u=5 by negating z and k, preserving the support count. The earlier upper bound log_8(6) remains. This is not a claim about any single integer g persisting.

Replay, in Python 3:
```python
r = 8
m = 8**r
t = 8*pow(9,-1,m) % m
p = [pow(t,j,m) for j in range(r)]
c = [7,5,5,7,7,5,5,5]
z = [1,0,1,0,1,0,1,-1]
s = sum(a*b for a,b in zip(c,p)) % m
w = sum(a*b for a,b in zip(z,p)) % m
k = w*pow(s,-1,m) % m
assert (s,w,k)==(12698671,1850433,2308751)
U,V=[0],[0]
for b in p:
    U=[(a+d*b)%m for a in U for d in (0,2)]
    V=[(a+d*b)%m for a in V for d in (-1,0,1)]
# Subtracting the fixed all-5 shift from U does not affect cardinality.
assert len({(v-k*u)%m for u in U for v in V})==1257237
```

The natural next pressure question is whether reachable pins k_r can make N_r(k_r)=6^(r-o(r)). It is not enough to find a generic slope outside the reachable quotient set.

[Plasma reflected words, L1–55](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/reflected_words.tex#L1-L55) keeps the full reflection bijection despite reading marginal word statistics; our quotient is not bijective, and its block theorem does not follow from marginal frequencies. Random archives: [signed-unit kernel](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/tower/STRUCTURE.md) retains a residue invisible to the index, [singular incidence loops](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session170_holonomy_homotopy_20261103/surfaces/SURVEY.md) show why one must keep the generators that survive gluing, and the [torus-knot lift audit](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/knots/AUDIT.md) separates stroboscopic from literal moves. None transfers its group or topological classification. [Hardy's last-hole decoder](https://github.com/eliottcassidy2000/each-problem/commit/ace4ed1fa22cedf1037bcce59f41a6767854accc) supplies the useful analogue: reserve a physical witness for each extension if the block is to be reusable.
