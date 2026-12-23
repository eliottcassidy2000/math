# 073: Exact all-order limiting density moments of dyadic adjacent quadratic rails

Scope: [000073-pke-from-dnf-learning-hardness](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000073-pke-from-dnf-learning-hardness) is cryptographic; manifest only inspected. Independent quadratic p-adic arithmetic for the Pollock adjacent-center form, extending [072](https://github.com/eliottcassidy2000/math/commit/8d091b25208f0261d3eae921f623674be368c7e0).

Let x,y independent Haar Z₂, Q_t=cx²+2^t d y² with c,d odd. Let R_t be its Radon–Nikodym density with respect to uniform Z₂ target measure, and Z_r(t)=∫R_t^r for any finite real r>0. The density exists by the explicit disjoint valuation decomposition below. For finite residue precision k, the corresponding normalized density pointwise formulas hold with recursive precision k−2 beyond the stated initial 3/4 digits.

## Primitive branches
At t≥3, odd x (mass1/2) gives density4 on c+8Z₂. Even x gives 4Q_{t−2}, mass1/2 and hence scaled density2. The primitives are disjoint, so
Z_r(t)=2^{2r−3}+2^{r−2} Z_r(t−2), t≥3.
At t=2, odd x and either y parity give two odd cylinders, each density2; same scaled branch. Thus Z_r(2)=2^{r−2}+2^{r−2}Z_r(0).

At t=1, odd x gives two mod8 cylinders density2 (each mass1/4); even x and odd y give two mod16 cylinders density2 (each mass1/8); both even scales by4 at mass1/4 so the density is unchanged. The cylinders partition all occupied nonzero targets by their rescaled valuation. Thus R1 is exactly 2 on the support (density1/2), zero elsewhere, and Z_r(1)=2^{r−1}. The finite formula for k>=4 is Z_{r,k}(1)=3·2^{r−3}+(1/4)Z_{r,k−2}(1).

## Unit-unit terminal (t=0)
Exactly one variable odd gives its relevant unit square class mod8, plus shifted-by-four class according to the other's parity at half the next digit; each cylinder density1 from this branch. Both odd yields density2 on c+d mod8. Both even scales by4 at mass1/4, retaining the density. The resulting exact limiting laws are:

* c≡d mod4: the two primitive odd cylinders have density2 (the two mixed parity branches overlap); the valuation1 cylinder density2; then both-even rescaling. R0 is 2 everywhere on its support (measure1/2). Z_r=2^{r−1}.
* c+d≡4 mod8: all odd values have density1. Every positive even valuation (v2=2,4,6,...) has density3 (at valuation2 the both-odd cylinder density2 adds the rescaled odd density1; deeper even valuations repeat). Odd valuations have density0. Therefore Z_r=1/2+3^r/6.
* c+d≡0 mod8 (split): all odd values density1, valuation1 density0; valuation v≥2 has density v−1. Indeed the primitive both-odd branch adds2 at v>=3, with recursion from v−2; at v2 density1, v3 density2. Therefore Z_r=1/2+Σ_{v≥2}2^{−v−1}(v−1)^r, finite every finite r, but unbounded essential supremum.

These prove all limiting moments for every t by the finite recurrence; only the split terminal has a logarithmically growing peak (in finite precision, mass at the all-zero target sums shell contributions). Fixed t only rescales this singular branch, preserving boundedness of each finite moment. There is an additional valuation-depth transition if t itself grows with k, a separate nonuniform problem.

## Examples
For adjacent centers m=2,5,6,18,19 used in the five-center dyadic palette, t=1,1,1,1,2 respectively. The four t1 charts have exact uniform density2 on their occupied Haar support; the m19 chart has c=19,d=5, c+d=24≡0 mod8, hence split terminal and unbounded peak. At t2 its second density moment is Z_2(2)=1+Z_2(0). Here Z_2(0)=1/2+Σ_{v≥2}(v−1)²2^{−v−1}=1/2+(1/4)Σ_{j≥1} j²/2^j=2, so Z_2(2)=3. The split example retains infinite min-entropy loss at growing depth even though all finite moments remain bounded. This distinguishes a coverage palette by actual probability weights.

## Dictionary
The recent peer double-critical cubic 2→3 and triple-critical 3→4 smoothing thresholds have a literal quadratic-form analogue: the split S₀ rank-two disk has logarithmic min-entropy defect, while t1 is perfectly flat on its support. The older centered reserve digits, 1/8 modular wedge, and Sierpinski dyadic scaling give the physical register picture. This is local density arithmetic; neither exact support nor all moments prove positive Pollock or prime adjacency.
