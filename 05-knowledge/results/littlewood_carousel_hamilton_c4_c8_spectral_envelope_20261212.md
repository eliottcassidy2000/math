# C₄ and C₈ leave a 0.000036 gap above the carousel

For a balanced skew tournament kernel K with |K(x,y)|≤1, put x_j=λ_j² for one representative of each pair of nonzero singular values. The [Fredholm Hamilton profile](https://github.com/eliottcassidy2000/math/commit/be765daa729bbc8b79c7c695abeb5f0518b28bcb) is
```
R_K(t) = exp(2 Σ_j atanh(t² x_j)),   |t|≤1.
```
This note bounds the determinant profile itself, and does not claim that every dense finite sequence has the corresponding actual Hamilton limit at nonzero bias.

The sharp four- and eight-cycle inequalities reduce the previous full-bias bound 2.85740118 to **2.85599374**, above the carousel's 2.85595789. Thus about 97.5% of the previous gap closes. The remaining gap is real in this scalar relaxation: these individual moment inequalities, together with trace and the sharp operator norm, cannot by themselves prove the carousel optimal.

## Three trace constraints

We have Σ x_j≤1/2 by Hilbert–Schmidt and x_j≤4/π² by the sharp skew norm. Because K is balanced, the tournament kernel W=(J+K)/2 splits into constants and the centered skew operator. Thus for ℓ=4,8
```
2^ℓ tr(W^ℓ) = 1 + 2 Σ x_j^(ℓ/2).
```
The [sharp C₄ and C₈ bounds of Grzesik–Král'–Lovász–Volec](https://arxiv.org/pdf/2008.06577#page=25), in normalization 4/3 and 332/315, therefore give
```
Σ x_j² ≤ c=1/6,       Σ x_j⁴ ≤ M=17/630.
```
They apply to weighted tournament kernels by graph sampling, or directly in the tournamenton framework.

Let a_* and u_* be the two positive values satisfying a_*≥u_*, a_*²+u_*²=c, a_*⁴+u_*⁴=M:
```
a_*²=(c+sqrt(2M−c²))/2,       u_*²=c−a_*².
```
Numerically a_*=0.4052785372 and u_*=0.0491525580. Write h(x)=atanh(t²x)−t²x. The exact new envelope is
```
log R_K(t) ≤ t² + 2[h(a_*)+h(u_*)]       for |t|≤1.
```

## Scalar proof and sharpness of this relaxation

Let a=max x_j and u=√(c−a²). The claim at t=0 is immediate; use the positive-coefficient series for h otherwise. If a≤√(c/2), monotonicity of h(x)/x² gives Σ h(x_j)≤2h(√(c/2)). If √(c/2)≤a≤a_*, the remaining second moment is at most u². Each remaining x_j≤u, and the same monotonicity gives their total h at most h(u). Now h(a)+h(u) is increasing when a≥u: its derivative is
```
t⁶ a [a/(1−t⁴a²) − u/(1−t⁴u²)] ≥ 0.
```
It consequently reaches at most h(a_*)+h(u_*).

If a≥a_*, let v=M−a⁴. In this region v≤u⁴. The tail cubic sum is at most u√v by Cauchy–Schwarz on its second and fourth moments. Since h(x)/x³ increases, the total is at most
```
H(a)=h(a)+h(u)√v/u².
```
The factor h(u)/u² decreases as a grows. Differentiating only the √v factor therefore gives H′(a)≤h′(a)−2a³h(u)/(u²√v)≤h′(a)−2t⁶ a³/(3u). This is strictly negative: a≥a_*>2/5, u<1/√150, a≤4/π²<41/100, so the negative term exceeds 0.52t⁶ while h′(a)<0.203t⁶. Thus the upper bound in this third region is also reached at the join a=a_*. Combining with Σx_j≤1/2 gives the advertised envelope.

Finally consider the scalar optimization problem with only the three moment budgets and the pointwise cap. We have a_*<4/π² and a_*+u_*<1/2. Scale a_*,u_* down by 1−ε, then add sufficiently many identical small entries to fill the remaining first-moment budget. Their second and fourth moments can be made smaller than the available slack, and their h-sum tends to zero as their count grows. Let ε→0. This approaches the displayed bound, proving it is the scalar supremum. The construction is **not** a graphon construction. In particular optimizing these four scalar inequalities further cannot close the remaining graphon gap; a joint constraint or use of cycle extremal stability is needed.

## Reproducible arithmetic

```js
const c=1/6, M=17/630;
const a=Math.sqrt((c+Math.sqrt(2*M-c*c))/2), u=Math.sqrt(c-a*a);
const h=(t,x)=>Math.atanh(t*t*x)-t*t*x;
for(const t of [.5,.75,1]) {
 const cap=4/Math.PI**2;
 const old=Math.exp(2*(Math.atanh(t*t*cap)+Math.atanh(t*t*(.5-cap))));
 const upper=Math.exp(t*t+2*(h(t,a)+h(t,u)));
 const carousel=Math.cosh(t)/Math.cos(t);
 console.log({t,carousel,upper,old,remaining:upper-carousel});
}
```
