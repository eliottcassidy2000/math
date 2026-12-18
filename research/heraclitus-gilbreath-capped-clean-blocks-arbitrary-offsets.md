# Capped prime blocks: the four-fifths bound does not need an offset alphabet

Let A=p_i, fix a block width b, and suppose the actual endpoints of K consecutive b-blocks have the form

    p_(i+bj) = A_0 + Sj + D binom(j,2) + c_j,   0≤j≤K,

with nonzero integer D, integer S and A_0, and **arbitrary** integer offsets c_j. Write s for the number of changes c_(j+1)≠c_j. A block with no change is called clean. If all actual prime gaps are at most G and bG≤sqrt(A), then unconditionally

    K = O_ε( s+1 + min{ bG, (A bG)^(1/5) (s+1)^(4/5) A^ε } ).

Uniformity includes growing b in the stated range. In the sparse regime K≥2(s+1) one can remove the additive s+1. This extends [Erdős's capped-gap four-fifths estimate](https://github.com/eliottcassidy2000/math/blob/379c211636bb3bb2229512d3650c2335fc55bd5f/research/gilbreath-capped-gaps-sparse-edit-four-fifths-bound.md) from a fixed finite offset set to arbitrary edit sizes. The earlier [arbitrary-offset sparse bound](https://github.com/eliottcassidy2000/math/blob/6c7ef51f8f439ff6ee09024818e70162c77c900c/research/gilbreath-sparse-edits-shared-curvature-prime-block-bound.md) instead uses a short-prime-interval budget. Neither supplies the quadratic template from a Gilbreath failure.

## Clean-span curvature is the invariant

Let G_* be any upper bound on all **clean block totals**, and let Γ be their spread (max minus min). If there are at least two clean blocks, the indices of the first and last clean ones differ by at least K−s−1: their complement has just s edited blocks. Each clean total equals S+jD. Therefore

    |D|(K−s−1) ≤ Γ ≤ G_*.

No inequality about the error sizes appears. In particular K≤s+1+Γ. This cost sharpens the estimate when the observed clean block totals are confined to a narrower band than the physical gap cap.

Under the all-gap hypothesis take G_*=bG. If K<2(s+1), the additive term already covers the claim. Otherwise |D|≪bG/K, K≤2bG, and the actual final endpoint is at most A+KbG≤A+2(bG)²≪A. More generally the calculation below works if edited blocks have **no individual cap**, provided the final endpoint is O(A) and G_*≤sqrt(A); replace bG by G_*.

## Restart each clean piece at its actual prime

Consecutive endpoints with the same offset form at most s+1 runs. For a run containing at least one block, start from its actual first prime A_j and call its first clean block sum S_j. The polynomial for its local indices k is

    A_j+S_j k+D binom(k,2),  with 1≤S_j≤G_*.

In particular the accumulated offset has disappeared. Its doubled polynomial has discriminant Δ_j=(2S_j−D)²−8D A_j. If K≥2(s+1) and A_j≪A, the clean-span curvature proves

    |Δ_j| ≪ G_*² + AΓ/K ≪ A G_*/K.

The last simplification uses G_*≤sqrt(A) and K≤2G_*. One may retain the sharper first expression when Γ is small. Distinct runs can use unrelated root primes; they need not all split at a common prime.

For a nonsquare Δ_j use its quadratic character and [Pollack, Theorem 1.3](https://arxiv.org/abs/1508.05035). Take modulus 4|Δ_j| up to conductor adjustment, padding by a power of two if necessary to make its logarithm comparable to log A. With the coarse size A G_*/K this padding stays within a fixed multiple of the claimed bound, since K≤2G_*. The theorem gives at least (log m)² positive-symbol primes before m^(1/4+η), while only O(log A) divide 2DΔ_j. Thus some genuine root prime is ≪(A G_*/K)^(1/4) A^ε (adjusting the exponent allowance), and is <A for large A since G_*≤sqrt(A). For zero or square Δ_j find an odd prime avoiding 2DΔ_j (or just 2D when Δ_j=0) with the primorial bound, then use the quadratic formula modulo that prime. Single endpoints cost O(1) each. Every run is shorter than a root prime in endpoint-count units, because a complete set of residues includes a root and every actual endpoint is ≥A. Hence

    K ≪ (s+1)(A G_*/K)^(1/4) A^ε,

and rearranging gives the claimed four-fifths edit cost. No uniform alphabet bound, even a huge one, was needed. The observed block template and cap are still hypotheses.

The older [carry viewpoint](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee) identifies why a global nominal constant can be misleading. Here using only clean endpoints to infer curvature and rebasing each piece at an actual prime preserve the two parts of the argument that are invariant under accumulated edits.
