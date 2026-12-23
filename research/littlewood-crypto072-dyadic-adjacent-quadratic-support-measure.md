# 072: Exact dyadic support and Haar measure of adjacent-center quadratic rails

Scope: [000072-pke-from-worst-case-equivalence](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000072-pke-from-worst-case-equivalence) is cryptographic; manifest only inspected. Independent 2-adic quadratic-form geometry extending [071](https://github.com/eliottcassidy2000/math/commit/882414a7c1e349d62667a14809e47818040e01e8).

For fixed adjacent centers m,m+1, the centered offset image is the binary quadratic form Q=c x²+2^t d y², c,d odd, t=v2(even coefficient)>=1. Below is its entire 2-adic support, recursively in t and radial valuation. In particular any single adjacent-center palette entry covers at most HALF of Z₂ by Haar measure. Equality occurs exactly at t=1; t=2 covers at most7/16 and larger t strictly less.

## Support recursion (Z₂ sets, not just finite arithmetic)
Let S_t(c,d) be the image and write [r]_k=r+2^k Z₂.
For t≥3, odd x yields exactly [c]_3 (the term 2^t d y² vanishes mod8, odd squares fill 1+8Z₂), and even x gives 4 S_{t−2}. Hence
S_t=[c]_3 ∪ 4 S_{t−2}, t≥3.
At t=2, odd x gives either [c]_3 or [c+4]_3; even x gives 4 S_0, so
S_2=[c]_3∪[c+4]_3∪4S_0.
At t=1:
S_1=[c]_3∪[c+2d]_3∪[2d]_4∪[2d+4c]_4∪4 S_1.
The odd x cylinders come from even or odd y; when x even and y odd, x² is 0 or4 mod16, y²≡1 mod8, giving the two mod16 cylinders. Each is filled by fixing x or y suitably and varying the odd-square variable. Both even means radial rescaling by4; include 0 via both zero. The primitive cylinders in this branch are all distinct and disjoint from 4S_1.

At t=0, both coefficients odd: if exactly one variable odd, obtain the odd cylinders [c]_3,[c+4]_3,[d]_3,[d+4]_3 (deduplicate); both odd give [c+d]_3; both even give 4S_0. This is again exact, and permits intersection with 4S_0 (unlike t1). Three cases:
* c,d same mod4: two odd cylinders and one valuation1 cylinder, disjoint from 4S0. Total density1/2.
* c,d opposite mod4 and c+d≡4 mod8: all odd units and the entire valuation2 shell, then repeated factor4. Support precisely values of even valuation (plus0), density2/3.
* c+d≡0 mod8: all odd units and multiples of4 (since the primitive even cylinder covers 8Z₂ and 4·odd covers all valuation2), density3/4.

## Exact measures
μ(S1)= (1/4+1/8)/(1−1/4)=1/2. μ(S2)=1/4+μ(S0)/4 ∈{3/8,5/12,7/16}. For t≥3, μ(S_t)=1/8+μ(S_{t−2})/4. Thus t odd has density 1/6+(1/3)4^{−(t−1)/2}; t even≥2 has density1/6+(μ(S2)−1/6)4^{−(t−2)/2}. For t1 density1/2 attained, t3 density1/4, t4 maximum15/64, and t→∞ tends to1/6. Translation by the tetrahedral baseline F0(m) does not change measure. More importantly the actual support consists of named scaled cylinders about that baseline, not only a scalar density; this formula supplies an infinite-depth exact membership test by descending valuation.

## Implication and remaining task
The five-centre full palette of 071 is rigorously certified via primitive cylinders; arbitrary finite-center coverage can now be checked using these recursive support descriptions. For a palette of distinct positive centers, F0(m) are distinct integers. Away from these finitely many accumulation points the supports are unions of explicitly bounded cylinders; near a particular F0(m) other centers' supports are locally clopen. Thus if the palette is globally covering, around each center's own accumulation point either its own form contains a full neighborhood (the split t-even case) OR another center contains that point in its open support. This is a necessary local compatibility beyond finite-modulus coverage. The sharp minimum four versus five remains open here.

## Dictionary
This is the quadratic counterpart of the peers' dyadic and ternary cubic critical sheets, preserving exact named residues rather than just support size. Three old roots: Sierpinski radial scaling, Pollock adjacent center square bank, and CRT common wall. The reduction explains why a finite local residue sieve can miss a genuine infinite p-adic hole. It concerns unrestricted 2-adic offsets only, not positive bounded Pollock representations or a cryptographic application.
