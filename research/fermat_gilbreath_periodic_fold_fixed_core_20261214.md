# Periodic shared folds: the exact interval that survives

This is the normalized same-parity Gilbreath model from the [capped fold note](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a). A driver e acts on heights as |h−e|. We classify indefinitely repeated physical driver words **if an exact word repeats**. We do not infer repetition of the integer drivers from repetition of residue-wheel colors.

## Theorem

Let W=(e₁,…,eᵣ) be a nonnegative integer word with C=max eᵢ>0, F its fold composition, and G=F². There is an interval [a,b]⊆[0,C] with integer endpoints such that:

1. The recurrent heights at the beginning of the period are exactly the integers in [a,b]. On this interval G is the identity, while F is the identity or reflection.
2. For d≥C, start with all heights I_d={d mod 2,d mod 2+2,…,d}. At even period boundaries the eventual image is precisely [a,b]∩I_d. In particular periodic W resets that entrance rail if and only if its intersection with [a,b] has one point. This is a finite criterion for irreversible pair survival, independent of total driver charge.
3. The exact core can be found with O(r log(C+1)) scalar arithmetic operations by finding the first and last integer zeros of G(x)−x. The set image stabilizes after at most floor(d/2) pairs of periods, and this worst-case bound is sharp.

## Proof

Each absolute-value fold is 1-Lipschitz and maps [0,C] into itself. For x>C, as long as the trajectory stays above C, it subtracts each driver, with some strictly positive subtraction in every period. Therefore F(x)<x for x>C, and there are no recurrent heights there. Within a finite periodic orbit, all pairwise distances are preserved: the orbit comes back to the starting pair, so the nonincreasing chain of distances must be constant. A finite subset of a line admits only identity and reflection as isometries, so every period has length at most two. Consequently G is fixed exactly on the recurrent set, and G has no nontrivial cycle.

On the real line segment [0,C], G(x)−x is continuous and nonincreasing by the Lipschitz bound. It is nonnegative at 0 and nonpositive at C. Its zero set is therefore a nonempty closed interval. The maps here are piecewise ±x+b₀ with integer breakpoints and integer intercepts: induction under folding adds only integer crossing locations. Since G preserves each integer parity, every affine branch has even intercept (evaluate at an integer endpoint). Thus an isolated endpoint of the zero set is either an integer breakpoint or solves −x+b₀=x with b₀ even. This proves integral endpoints and justifies the two binary searches.

On I_d, every image after two periods is a parity interval: adjacent heights differ by two, and their images have the same parity and differ by at most two. Also G(I_d)⊆I_d, so the sequence of images nests. Before it stabilizes, at least one integer point disappears at each pair of periods. At stabilization G permutes the remaining finite set, so each remaining point is fixed; conversely every fixed point in the starting rail stays. For the sharp example W=(1), G on even heights sends 0 to 0 and x≥2 to x−2. From even d it takes d/2 two-period rounds. The all-zero word is the identity at every height.

## Test the proposed clearance obstruction exactly

For a center x in the core, follow x₀=x,x₁,…,x₂ᵣ=x through two copies of the period. The largest radius ρ for which the full real interval [x−ρ,x+ρ] survives pointwise at even boundaries is
```
min( x, min_i |x_(i−1) − e_i| ),
```
with drivers indexed through both copies of the period. If ρ is at most the displayed minimum, each step acts isometrically on the whole moving interval, and the final isometry fixes the center. It cannot be a reflection of positive width, since a two-cycle of G would make a four-cycle of F. Conversely the first step at which a driver lies strictly inside the moving interval strictly decreases diameter, which no later fold can restore. Thus clearance is exact, not merely sufficient. In particular, two adjacent states x−1,x+1 on a parity rail survive precisely when the returning center has clearance at least one. Center return and clearance are needed in the unreduced heights.

A cyclic shift of the word transports the core isometrically, but transports its parity with it. Write F=BA and the shifted return as AB, where A is the moved prefix. Then A intertwines the two returns, hence their squares. It bijects their periodic sets since B is an inverse followed by a permutation on each periodic set. Moreover A cannot decrease any distance between core points because B cannot increase it and F preserves it. The phase therefore preserves the reset count **only with the transported entrance parity**. The same physical even rail resets for W=(1,3) (core [1,3], only even height 2), but does not for W=(3,1) (core [0,2], even heights 0 and 2 forever). Equal multisets and unbounded repeated charge cannot distinguish these cases. If the sum of the drivers is odd, F swaps parity and is a reflection of its core, so the two parity counts agree.

## Finite check and boundary

An independent enumeration over all 19,524 nonzero words of lengths 1–6 on the alphabet 0–4 matched the computed core against 149,532 scalar fixed-point checks, checked all one-place cyclic shifts, and matched the actual stabilized sets on 97,620 entrance rails. The mathematical classification is exact; these runs are sanity checks. The [finite-word backward capacity test](https://github.com/eliottcassidy2000/math/commit/1b70d540953bf1093d83df9dc5941e3c9c5b13b1) complements this infinite-period criterion. For primes, a residue-period lookalike does not certify the absolute fold comparisons or the matched entrance rail. No claim is made about their existence indefinitely in the prime array.
