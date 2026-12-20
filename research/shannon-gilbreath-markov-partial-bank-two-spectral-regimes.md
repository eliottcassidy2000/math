# Two exact spectral regimes for a proper Pascal terminal bank

[Cauchy's grouped-trace theorem](https://github.com/eliottcassidy2000/math/blob/e0d72e9763db830487fba31c79226eb10efb3079/research/cauchy-gilbreath-markov-full-bank-singleton-spectral-rate.md) settles the full bank. A proper bank has a real regime change: near a symmetric chain the maximizing mask has two marked sites, whereas at sufficiently small positive transition correlation (with stationary bias nonzero and fixed), it is a single run of the shortest admissible length. These need not be the same mask.

Let B be the least power of two at least k, k<B, and R=B−k. The k terminal masks span the first k complemented-bit monomials in binary order. Relabeling by bit complementation just reverses the cyclic word and does not change the trace. Work with uncomplemented bit coordinates below. Set D=ceilpow2(R) and J=ceilpow2(R+1).

## Exact membership constraints

The mask on just sites i,j belongs to the space iff i and j agree modulo D. Indeed the polynomial for the pair is the sum of two point indicators. Its highest nonzero monomial index is B−1−2^v, where v is the lowest differing digit of i,j: deleting that digit from the full monomial is the first time exactly one of the point indicators contributes. Hence membership is equivalent to 2^v≥R. In particular the smallest cyclic distance of any admissible pair is D.

The shortest nonconstant single-run mask has weight J, up to taking its complement. An aligned run of J sites belongs, since its indicator fixes only high digits and has top monomial index B−J<k. For necessity, consider an interval of cyclic length ℓ. The coefficient at index B−2^a counts, modulo two, the sites in the interval whose low a bits are zero. If 2^a≤R that monomial is disallowed. Starting with 2^0 dividing ℓ and inducting, if 2^a divides ℓ the count is exactly ℓ/2^a, so 2^(a+1) divides ℓ. This forces J to divide any admissible run length, even if the run wraps.

## Which pair wins, and when it beats all other masks

Use the reversible transfer eigenbasis A=diag(1,λ), C=D_sign A D_sign in the original sign basis and written in the A-eigenbasis after conjugation. Put s equal to stationary sign mean. Then C_11=λ+(1−λ)s², C_22=1−(1−λ)s², and C_12²=(1−λ)²s²(1−s²). At cyclic pair distance j the block trace is
```
C_11² + C_22² λ^(B−2) + C_12²(λ^(j−1)+λ^(B−j−1)).
```
It is largest at j=D since the last parenthesis decreases up to the midpoint. Every nonconstant mask in a proper bank has even weight (the full monomial is absent). For B≥8 all competitors of weight from 4 to B−4 are bounded by the grouped trace at weight 4. Subtracting that from the best pair trace gives exactly
```
(1−s²){λ²(1−λ²)(1−λ^(B−6))
       −(1−λ)²s²(1−λ^(D−1))(1−λ^(B−D−1))}.
```
Whenever this is nonnegative the pair at distance D achieves the largest block spectral radius. This is an explicit small-asymmetry region for every fixed λ>0. For B=4 all competitors are already pairs. If D=1 the grouped-pair theorem applies for all λ>0.

## The small-correlation regime

Hold 0<|s|<1 fixed and let λ tend to zero. At λ=0 each transfer is a rank-one projection, and a cyclic word with j runs of the marked symbol has trace s^(2j). This strictly separates the one-run masks from all others uniformly over the finite bank. Thus for sufficiently small positive λ the optimizer has one run. Among one-run masks the grouped trace is convex in the weight and symmetric under complement, so the shortest admissible run of weight J wins. For R≥2, J≥4: a pair is not an optimizer in that regime. The comparison concerns fixed finite banks in the asymmetric Markov residue proxy, not correlations of actual prime residues. The intermediate region is not classified here.

Archive lenses: a marked dyadic rung forces the pair distance to live in a named residue lane; the convex Mondrian profile suggests testing permitted endpoints rather than the unconstrained minimum; and the rooted tournament deletion dictionary separates level-wise counts from the positions that realize them.
