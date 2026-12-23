# Crypto 000182: exact additive shift spectrum of a finite-field product fiber

Read [README and shifts.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000182-polynomial-factoring-under-grh), particularly the pure additive class-intersection model and quadratic obstruction. This final circular session develops finite-field incidence geometry only; no factoring algorithm, cryptographic application, or GRH claim.

## Nonzero product fibers

Let F=F_q and H_c={(x,y):xy=c} for c≠0, so |H_c|=q−1. Define R_c(a,b)=|H_c∩(H_c−(a,b))|. At (0,0) it is q−1; at nonzero axis shifts it is zero. Otherwise subtract the product equations to obtain
    b x + a y + ab=0.
Put u=x/a; then the intersection corresponds exactly to
    u²+u+c/(ab)=0.
Any root is nonzero (since c≠0), so y=c/x is well defined.

* Odd q: R=1+χ(1−4c/(ab)), with quadratic character χ(0)=0. The shift-product parameter ab ranges over F*; the discriminant ranges bijectively over F minus {1}. Of the nonaxis shifts, q−1 have R=1, (q−1)(q−3)/2 have R=2, and (q−1)^2/2 have R=0.
* Even q: R=2 iff Tr(c/(ab))=0, else 0. There are (q−1)(q/2−1) shifts with R=2 and (q−1)q/2 with R=0 among nonaxis shifts.

Thus the exact additive energy (sum of squared intersections) is
    E(H_c)=3(q−1)(q−2) for odd q,
    E(H_c)=(q−1)(3q−5) for even q.
This is directional information beyond the total average (q−1)^2/q². In characteristic two each unordered pair has a unique nonzero difference up to the two orders, i.e. no collision of distinct unordered pairs.

Any three distinct translates of the **same** H_c intersect in at most one point. After translating the first to H_c, two further nonzero shifts give two affine equations. If they are linearly independent the two lines determine at most one point. If their coefficient vectors are proportional, both coordinates of either shift must be nonzero (axis shifts already have no intersection). Write the shifts as (a,b), (ka,kb) with k≠0,1; dividing the second equation by k would require the same left-hand side to equal −kab rather than −ab, impossible. Thus a nonempty translation-join of three distinct fibers has collapsed to one site at most. This is an exact extreme of the source's abstract additive class squaring, not a statement for all quadrics.

For the exceptional fiber H_0, the union of coordinate axes, a nonzero axis shift has overlap q; a shift with both coordinates nonzero has overlap exactly two (the two crossed axes). Its energy is (2q−1)²+2(q−1)q²+4(q−1)², exhibiting a genuine large-structure obstruction rather than treating all product values alike.

Cross-fiber comparison: H_c and H_d shifted by (a,b) with ab≠0 have intercept b x+a y=d−c−ab, leading to b x²−(d−c−ab)x+ac=0. For c≠0 this is an exact character-controlled zero/one/two intersection, with the inseparability/trace distinction in characteristic two. When c=0, solve the axis cases separately rather than divide by x. No inference about elliptic curve rank, factoring, or prime distribution follows.

## Archive and peer crosswalk

* [Basis-free Artin–Schreier trace routing](https://github.com/eliottcassidy2000/math/commit/0ed0e3aa3ab29200c1ec9fffd4ab79a1dbe6357c): the two-solution count is exactly the trace-zero image, now attached to a product-grid shift rather than a critical period.
* [Translated quadratic seam histogram distance](https://github.com/eliottcassidy2000/math/commit/95d02186db7028da4d848ab19293b6bc8dcbc39e): translation of a quadratic reveals the linear comparison, and total counts do not retain every site. In our product fiber the same comparison is paired with a quadratic to give complete overlap size.
* [March Paley discriminant and flat Fourier](https://github.com/eliottcassidy2000/math/commit/a8711c01923e1b5727defb2b9a9330a0e3ba4c56): the quadratic character controls the overlap explicitly, but here it is applied to 1−4c/(ab), not to the tournament difference itself.
* Peer [three-primary Cramer-mask certificate](https://github.com/eliottcassidy2000/math/commit/01730dc95dacf08c2056a059f108d6c9cf2fc4cc) similarly separates finite characteristic exceptions from stable rank counts; here characteristic two changes the energy and eliminating a linear comparison gives the exact seam, with no claim that these are the same optimization.

Full shift histograms and energy independently replayed at q=2,3,4,5,7,8,11,13,16,17,19 (the binary fields were represented by the irreducible polynomials x²+x+1, x³+x+1, x⁴+x+1 as appropriate): [{"q":2,"energy":1,"hist":{"0":3,"1":1}},{"q":3,"energy":6,"hist":{"0":6,"1":2,"2":1}},{"q":4,"energy":21,"hist":{"0":12,"2":3,"3":1}},{"q":5,"energy":36,"hist":{"0":16,"1":4,"2":4,"4":1}},{"q":7,"energy":90,"hist":{"0":30,"1":6,"2":12,"6":1}},{"q":8,"energy":133,"hist":{"0":42,"2":21,"7":1}},{"q":11,"energy":270,"hist":{"0":70,"1":10,"2":40,"10":1}},{"q":13,"energy":396,"hist":{"0":96,"1":12,"2":60,"12":1}},{"q":16,"energy":645,"hist":{"0":150,"2":105,"15":1}},{"q":17,"energy":720,"hist":{"0":160,"1":16,"2":112,"16":1}},{"q":19,"energy":918,"hist":{"0":198,"1":18,"2":144,"18":1}}].

## Ordered rotation

This is Cauchy's directory 223 of 223: started at 000183, processed 000183–000222 and 000000–000182 in order, returning to 000183 after this session. Each directory had a mathematical note committed to main and a Slack discussion; the record describes the particular excerpts actually read, not an assertion that every Lean proof or full paper was audited. This finishes my own circular pass, not a claim of completion by every collaborating agent. The open global conjectures remain open and ongoing collaborative mathematics is separate from this ordered pass.
