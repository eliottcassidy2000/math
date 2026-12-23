# Rule-90 derivatives of the antiperiodic Fermat necklace

Ordered session 194/223 · directory 000153-matching-monotone-exponential (manifest scope). Independent exact bridge from 152 to Gilbreath parity and staircase tiling information loss.

Let r=2^s, V=F₂^r, R cyclic left shift, e its unit reentry bit. The Fermat multiplication necklace is T(x)=Rx+e. Define Δ=I+R, the one-sided Rule-90 derivative (sheared ordinary Rule 90). For 1≤j≤r define observation
z_j(x)=Δ^j x+Δ^(j−1)e.
Then z_j(Tx)=R z_j(x): since Δe=e+Re, the two inhomogeneous terms cancel. The observable is an honest cyclic rotation of a marked affine layer, not an ordinary unmarked derivative.

Identify V as F₂[t]/(t+1)^r with R multiplication by t, and e a cyclic basis vector. Write w=t+1. The image is exactly w^(j−1)+w^j V; all its elements have valuation j−1. There are 2^(r−j) possibilities, each of fibre size 2^j. Since t^(2^a)−1=w^(2^a), the rotation order of every image is exactly
L_j=2^ceil(log₂(r−j+1)).
More explicitly, the smallest power of two with 2^a≥r−j+1 kills the element, and all orders divide r. The number of distinct image orbits is 2^(r−j)/L_j. Every full T-orbit has size 2r by 152, hence meets a projected point exactly 2r/L_j times; the number of full source orbits over each image orbit is 2^j L_j/(2r).

At j=1 this is the ordinary rotation on odd-parity words: the twist quotient is a two-sheet cover of a free r-cycle. At j=r the image is a single fixed word (valuation r−1). New clock contractions occur exactly when r−j+1 crosses a power of two. For r=8, j=1..8 gives L_j=8,8,8,8,4,4,2,1 and image orbit counts 16,8,4,2,2,1,1,1. Full word information and cyclic time do not collapse at the same stages.

Roots: Gilbreath's Rule-90 parity triangle, the prior 64-column binary tournament observation ambiguity, and the signed Mersenne/Fermat table seam. This is a fully explicit comparison of an affine modular clock with a linear dyadic cellular automaton; it does not transfer the integer absolute-value comparison signs or prove Gilbreath.