# The alternating dyadic interpolant, three-child Fibonacci charts, and the signed return

The [archive map](ARCHIVE.md) distinguishes the previously recorded formulas from this explicit reconstruction.

## 1. Specify what touching the powers means

For a=4^k, k an arbitrary integer, prescribe the three successive values
    F(a)=a,   F(2a)=a,   F(4a)=4a.
In the straight version, F is flat on [a,2a]; on [2a,4a] its slope is 3/2. Thus the even powers of two meet the upper line y=x and the odd powers meet y=x/2. This normalization is stated explicitly rather than attributed to an unidentified old formula. The two pieces glue continuously, and F(4x)=4F(x). In log scale F(x)/x is periodic with period log 4.

For a C-infinity version preserve the plateau and replace the normalized ramp t=(x−2a)/(2a) by
    F(x)=a+3a·B(t),
    B(t) = ∫_0^t b(s)ds / ∫_0^1 b(s)ds,
with b(t)=exp(−1/(t(1−t))) for 0<t<1 and zero elsewhere. B runs strictly from 0 to 1 and all positive-order derivatives vanish at the endpoints, so the scaling, plateau, and exact powers are all preserved on x>0. The bump choice is flexible. Another choice, B(t)=3t²−2t³, is C¹ at the joins and gives peak physical slope 9/4. It is not C² at the joins.

**Sharp slope price.** Every monotone C¹ exact repair has slope zero at both ramp ends and average ramp slope 3/2. Its maximum is strictly greater than 3/2. Nevertheless the infimum of these maxima is 3/2, even among C-infinity repairs: replace b by smooth cutoffs in [0,1] equal to 1 except in endpoint collars of width ε, scale by its integral and let ε→0. Therefore there is no unique forced smoothing or positive gap above the old peak slope.

**Two no-go results.** Exact monotone matching of F(a)=F(2a) forces an interval of constancy; a nonconstant analytic function on x>0 cannot do that. Extension to x=0 is continuous but cannot be differentiable at zero: F(a)/a=1 and F(2a)/(2a)=1/2 on sequences approaching zero. Smoothing every positive seam is not smoothing the accumulation point.

**Finite refinement versus dense locking.** One can split a fixed ramp into finitely many subintervals, keep all old straight-line values at their endpoints, and give each interval a rescaled smooth bump carrying exactly its required rise. But if recursively chosen endpoints become dense and every old linear value is preserved, continuity forces the original line on the entire ramp. Likewise a continuous derivative cannot be zero at a dense collection of seams unless the ramp is constant. These are genuine obstructions to simply iterating the same smoothing prescription forever.

## 2. Two literal three-child nodes from one Fibonacci decoder

In [Zeckendorf coding](https://www.mathstat.dal.ca/FQ/Scanned/26-4/capocelli.pdf) legal digit strings have no consecutive 1s. Read an infinite string at a reset boundary in the two macro blocks L=0 and R=10. In the real coordinate x=Σ d_j φ^(−j), with φ the golden ratio, L and R act by L(x)=x/φ and R(x)=1/φ+x/φ², respectively. They divide [0,1] into intervals with disjoint interiors (there can be two codes at an endpoint). This follows from φ^(−1)+φ^(−2)=1. Finite integer strings can end with an incomplete macro; the parent rule is on complete blocks, not on arbitrary truncated words.

The binary choice can be promoted to a ternary one in two natural ways:
    split L: {LL, LR, R} = {00,010,10}, widths (φ^-2,φ^-3,φ^-2);
    split R: {L, RL, RR} = {0,100,1010}, widths (φ^-1,φ^-3,φ^-4).
Both are complete prefix codes on reset blocks. Iterating either code yields a full ternary tree; deleting the last complete macro gives the unique parent. Counting that parent as the fourth incident edge at a nonroot node produces a literal 3+1. The first split recovers the *multiset* of the earlier Wythoff colour densities. This does not identify its cylinder labels with the user's historical colour list or with the additive gap colours of Session334.

## 3. A positive fruit test that tells the splits apart

Use the three positive widths ℓ₁,ℓ₂,ℓ₃ as normalized resistances, and give the three visible edges conductances x_i=1/ℓ_i. Since their sum of resistances is 1, the signed fourth conductance w=−1 cancels the series chain exactly. This is the Schur return of the [fruit tetrahedron](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), not a new independent child. For a ramp subdivided in those widths, keeping their total mass similarly fixes the parent endpoint even after the three profiles change. To be on the *positive fruit chart* the three conductances must also satisfy strict triangle inequalities: the fruit slacks are the three half-differences of their triangle.

- Split L gives conductances (φ²,φ³,φ²). They satisfy φ³<2φ², so there are actual positive slacks. The score is (2φ²+φ³)/2−3=2φ−3/2, not the integer target 4.
- Split R gives (φ,φ³,φ⁴). It misses the triangle condition by exactly 1 because φ⁴−φ³−φ=1. The fourth conductance still cancels the network, but one fruit slack is −1/2. Matching the number of children and even matching the signed return are both weaker than a positive realization.

The two real families therefore predict the same total ramp budget and a single parent reading, yet their positivity differs. This is the concrete synthesis: a local rule can preserve closure under recursion while losing the physical slice that made the closure useful. It gives neither a Collatz descent law nor a universal tournament selector.
