# Affine pinned Hall decoding needs no magnitude alphabet

The exponential universal bank in the [affine transport note](https://github.com/eliottcassidy2000/math/blob/fd1172f6d4c123ae8741320ae383393f876690b6/research/erdos600_hall_affine_two_exterior_transport_decoder_20261214.md) does not cause hardness for a fixed boundary. There is a polynomial-bit exact decoder for arbitrary binary-encoded shifts, with no assumption on the number or rank of cycle offsets. It even allows unequal exterior magnitudes: the only pairwise condition is that a single sign switch makes all exterior/exterior comparisons differences.

More precisely, fix any supplied rational terminal values and a rational trial price λ≥0. After switching, each two-exterior row has cost
```
|a_e x_u−b_e x_v−c_e|,   a_e,b_e>0,
```
where c_e is the value of its terminal form at the pins. Allow arbitrary positive absolute-affine unary terms and the weighted source subtraction −λ sum_v m_v|x_v−d_v| (d_v=0 before an optional affine gauge), together with constants. Then one can find the exact finite minimum or certify unboundedness in polynomial bit time. Consequently, when there is just one free-to-scale marked hub, the exact leakage ratio is polynomial even with arbitrary cycle offsets and inconsistent exterior magnitude ratios. This does not cover free optimization of several hub values.

## Recession test is one magnitude LP

Ignoring constants and shifts gives the homogeneous recession objective F_infty. The difference between F and F_infty is bounded absolutely by the sum of the absolute shifts with their coefficients. If F_infty has a negative direction, scaling it makes F unbounded below. Otherwise F is bounded below. Taking coordinatewise absolute values cannot increase F_infty: for an exterior row use ||a x_u|−|b x_v||≤|a x_u−b x_v|, and homogeneous unary magnitudes do not change. Thus test for a negative direction by one LP on nonnegative coordinates with weighted source norm one. Empty exterior sets only have the fixed contribution.

## Optimize signs by submodular minimization instead of a universal grid

For S a set of exterior parents, define f(S) to be the minimum of F subject to x_v≥d_v for v∈S and x_v≤d_v otherwise. Inside this orthant the negative source terms are affine, hence f(S) and a minimizer are obtained by an ordinary rational LP. The objective is bounded from the recession step, so these rational polyhedral programs attain finite values with polynomial-bit certificates.

The **set function f is submodular**. Indeed the original continuous F is lattice-submodular: every unary term cancels in F(x)+F(y)−F(x∧y)−F(x∨y), and each pair term is Monge because positive scaling preserves order and the absolute value is convex as a function of a difference. This remains true for arbitrary c_e. Take minimizers x,y for S,T. Their coordinatewise minimum is feasible for S∩T and their coordinatewise maximum for S∪T, even at a breakpoint where equality is allowed on both sides. Therefore
```
f(S)+f(T)=F(x)+F(y) >= F(x∧y)+F(x∨y) >= f(S∩T)+f(S∪T).
```
Use the polynomial value-oracle [Iwata–Fleischer–Fujishige submodular minimization theorem](https://arxiv.org/abs/math/0004089) on f, and call the same LP on the winning S. Every real vector belongs to one of the closed orthants, so this is the actual continuous minimum. Unlike a fixed grid min-cut, it need not represent every possible magnitude at a vertex. The algorithm has polynomial oracle count, and rational values from its polynomial-sized LPs have polynomial bit length.

## Recover a one-hub optimum

For a single hub z, split into z=0 and z=1 after simultaneous sign reversal and scaling. In the first branch the homogeneous problem is exactly the magnitude LP. In the second branch all terminal terms are rational constants, and the anchored boundary evaluator decides trial ratios (an unbounded trial contains a negative recession direction, also detected by the first branch). The optimum of the original homogeneous problem has polynomial rational bit length by the usual active-row vertex or rational LP bound in a fixed sign chamber. Exact bisection with a separation bound, retaining a rational genuine input from the feasible side, recovers the ratio and optimizer.

The all-ones exterior gauge and bounded path bank are thus optional for pinned boundary evaluation and for one-hub optimization. Positive two-parent transport signs on the switched exterior graph, rather than consistency of magnitudes or additive offsets, are the key assumption. Higher-valence exterior rows do not generally obey the same lattice inequality. This is a compact Hall result and not the Erdős #600 extremal separation.
