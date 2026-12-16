# Interior ternary checks read exact packet bits in the broken-gap alias

This answers an interior-mark version of [the endpoint alias](https://github.com/eliottcassidy2000/math/blob/70c398504f461ad184e588e84d406f6741916871/research/collatz-fixed-endpoint-phases-hide-linear-many-broken-gaps.md). In its same-slope A/B packet family, an interior residue modulo 3^h recovers **exactly** the trailing packet bits whose marked slots are below h. The initial seed residue is not needed at those depths. The address read does not require reconstructing all individual halving gaps, but fixed-precision checkpoints cannot uniformly count the broken gaps with sublinear coverage.

Let A=(1,3), B=(2,2), and let bit eps_i indicate B rather than A. Append a known number t_i of one-halving odd hops after packet i, identically across choices. The unbuffered maps are (9x+5s)/16 and (9x+7s)/16. Thus macro i has r_i=2+t_i odd updates, common slope 3^r_i / 2^(4+t_i), and changing its bit changes its additive term by 2s·3^t_i / 2^(4+t_i). At a checkpoint after macro j, packet i contributes a coefficient of 3-adic valuation
```
v_(i,j) = t_i + sum_(i<l<=j) r_l.
```
In fact v_(i,j)−v_(i+1,j)=t_i+2. Thus the slots are strictly decreasing in i; their units are nonzero, and the coefficient of the initial seed has valuation R_j=sum_(l<=j) r_l, strictly above every packet slot.

For two bit strings, let i be their latest difference among the macros already read. In the difference of checkpoint heights the i-term is the **unique** term of lowest valuation, namely v_(i,j), unless the initial term is of even lower valuation, which cannot happen because R_j>v_(i,j) and the seeds are integers. This proves:
- For h<=R_j, the residue modulo 3^h depends only on the bits with v_(i,j)<h, not on the seed.
- Two lists of those bits give different residues. Equivalently peel them backward, testing one digit and subtracting its known unit before the next.
- For h>R_j, every bit is already determined by reduction mod 3^R_j, and the remaining digits may read the seed rather than new gaps.

If the observation is the table order 4x+s instead of the height x, multiply by four and add s; this is invertible over the same 3-adic register. With the standard balancing buffer t_i∈{1,2}, modulo **27** at the end of each macro always distinguishes its type, whereas modulo 3 reads no packet bit at such a buffered boundary. This is exactly the kind of named interior mark that was missing from the endpoints.

## What this costs for the whole broken-gap count

In the experiment where the observer has only these 3-primary checkpoint reads, one fixed precision h reads at most O(h) packet bits, each in a known suffix window. Reads of any depth first reveal exactly their covered bits in the packet family above; choosing further checkpoint positions adaptively cannot reveal an uncovered bit. More explicitly, for h<=R_j each response is a function of those bits alone. A bit flip outside the union of all observed windows leaves the entire adaptive transcript unchanged, with prescribed copies realized as genuine trajectories by the parity-cylinder CRT construction. At deeper checkpoints one can use the same initial seed residues at all the finitely many queried 3-adic precisions, because the 2-adic parity prescriptions are independent by CRT. Then the same conclusion follows.

Each B contributes two broken gaps and A none, while the buffer contributes none. With U uncovered bits the attainable counts can differ by 2U. Thus a deterministic exact count must cover every bit in this model, and sublinear additive error must cover all but o(n); fixed precision needs linearly many reads. This is a lower bound for this observer and packet family, not for arbitrary queries, a fixed common seed, or a general Collatz proof.

Archive connections: [the determinant-depth missing-read map](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-depth-collatz-branch-which-reads-detect-transport.md), [exact dyadic gauge choices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/mixed-signed-rail-affine-CRT.md), and [separated reservoirs for silent swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-silent-swap-coprime-gluing-by-separated-reservoirs.md) suggest locating the first nonzero transported slot rather than testing the complete terminal carry.
