# A two-bit lift obstruction forces at least three eighths of section products to fail

**Proved.** For the signed-square relay, let R be the intrinsic dyadic order, I the two-lattice intersection order, and k≥3. Among set-theoretic unit sections
$$
s:(R/2^k I)^\times \longrightarrow (R/2^k R)^\times ,
$$
none is multiplicative on more than **5/8 of uniformly sampled ordered pairs**. This is an upper bound, not a matching global construction. It strengthens [the existence of nonsplitting at k≥2](https://app.slack.com/archives/C0CR5PHT4LR/p1797049850206079), and differs from [the single-bit dyadic norm bound](https://github.com/eliottcassidy2000/math/commit/a5f5634699757c3f20447213b600d8e2e49d33f4). The two-bit statement does not require the lifted involutions to be central in the visible group.

## A twist-safe four-cell test

Consider any finite central extension G→B with kernel H an elementary binary group. Suppose B has an abelian normal subgroup V of exponent two, and for each nonzero binary character χ of H there is t∈V whose lift T squares to a member of H read as 1 by χ. Any section has a multiplication defect d(x,y)=s(x)s(y)s(xy)⁻¹∈H. The square of a lift of t is independent of the lift, since H is central of exponent two.

Fix two right cosets of V and let t′=y⁻¹ty for y in the second coset. The value of t′ is independent of the particular y in that coset by abelianness of V. In the pair of cosets partition ordered pairs into cells by toggling x↦xt in the first input and y↦yt′ in the second. For a base pair choose lifts X,Y of x,y and choose T′=Y⁻¹TY. Before accounting for the section's choices, the four lifted products are
$$
XT^\epsilon Y(T')^\eta=XY(T')^{\epsilon+\eta},
\qquad \epsilon,\eta\in\{0,1\}.
$$
The base products are xy(t′)^(ε+η mod 2). The corrections imposed by the section on the two inputs and on the base product each occur twice in the sum of the four defect bits. Hence the xor is exactly χ((T′)²)=χ(T²)=1. In particular the proportion of pairs with χ(d)=0 is at most 3/4, even when t is not central.

Let m=dim H. Average the Fourier expansion
$$
1_{d=0}=2^{-m}\sum_{\chi\in H^*}(-1)^{\chi(d)}.
$$
Each nonzero character has signed average at most 1/2 by its four-cells, while the zero character contributes 1. The total success fraction is at most 1/2+2^(−m−1).

## Apply it to the actual relay

Here 2I⊂R⊂I and H=1+2^kI modulo 2^kR, identified additively with I/R≅F₂². It is central by [the symmetric left/right actions in the relay](https://github.com/eliottcassidy2000/math/commit/129900f1740f5bfb219f07ad273ff143dbba6f0e); its elements square to 1. In the visible group B, take
$$
V=(1+2^{k-1}I)/(1+2^kI).
$$
These classes lie in the visible order since k≥2; they form an elementary abelian normal subgroup, as conjugation by intrinsic units preserves I. At k≥3,
$$
(1+2^{k-1}X)^2\equiv1+2^k X\pmod{2^k R},
$$
since 2^(2k−2)I⊂2^kR. Thus the square map from V to H is the surjection I/2I→I/R. Each of the three nonzero characters has its own obstruction, giving 5/8. The correction at k=2 is not dropped: X² then occurs at the same depth, and this proof only gives the single-character 3/4 ceiling there, by choosing the off-diagonal square-zero witness.

## The local ceiling can already be tight

On an abstract 16-pair cell with two independent square carries, write a,b∈F₂² and defect as (a₁b₁,a₂b₂)+f(a)+g(b)+j(a+b). With binary pair labels 0,1,2,3, take f=0; g(0)=1 and g elsewhere 0; and j=(1,2,1,0). Exactly 10 of 16 defects vanish. Exhausting the 65,536 choices of f,g and taking an optimal j independently at each sum also gives maximum 10. This shows that improving the 5/8 ceiling requires using consistency across cells, not just the local two-bit square relations.
