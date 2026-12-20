# A single binary pulse repairs every cap-two column in its causal cone

The [finite polynomial pulse budget](gauss-gilbreath-polynomial-leftward-cooling-pulse-budget.md) counts ones on an integer-binary right column. When the k columns immediately to its left initially have values at most 2, the sharp universal count is **k**, not polynomially larger. More strongly, **one** right-hand 1 repairs every left column at the moment its cone reaches that pulse: at distance d it is binary by d steps after the pulse. Further pulses are not needed if the observation can wait for those steps and the right column remains binary.

## Cap-two cone lemma

On an initial row in {0,1,2}, every subsequent value is still in that alphabet. If a depth-t site equals 2, every initial entry in its t+1-cell cone is even. For t=0 this is immediate. For t≥1 the two parents must be 2 and 0. By induction the hot parent's entire cone is even. The other parent shares all but one of its initial sites with that cone. Its own parity is zero, and the coefficient of its one new endpoint in the mod-2 Pascal row is 1. Hence the new endpoint is even too. Conversely, on any such all-even cone the 2-indicator is exactly the Pascal XOR of the initial 2-indicators: division by 2 makes that cone binary.

## Boundary forcing

Consider any finite binary right-column history w(0),...,w(T), starting at the right boundary's initial entry. It can be realized by an initial binary row extending to the right: the mod-2 Pascal apex at time j has coefficient 1 on the j-th new initial bit, so prescribe the bits successively. Since the extension is binary, these simulated apices are actual integer 0s or 1s, not just residues. This extension preserves all values in the original left strip by the nearest-neighbor update and retains cap two everywhere initially.

Fix a left site at distance d, and suppose w(u)=1 and t≥u+d. The right boundary pulse's initial cone is contained in the left site's cone at time t. This cone cannot be all even, since the smaller cone has parity apex 1. By the cap-two lemma the left site cannot have value 2. This proves the claimed delay and remains valid for every later t within that certified right-hand binary history.

For a guarantee using only the number of ones on times a through b−1, k ones force at least one by time b−k, so every distance d≤k is repaired by b. The count is sharp: initialize the distance-k site to 2 and all intermediate sites to zero, and set the right column to 1 for the first k−1 steps. No pulse can reach the distance-k site before time k, and that site remains 2 through time k−1. For a fixed site and a known first pulse, elapsed time rather than additional pulses is the sharp resource.

For a column of actual prime half-gaps this argument is conditional on the cap-two left strip and the right column being genuinely binary; neither condition follows from Euler coverage or from prime parity.

## The same cone gives a linear pulse bound for every height cap

The cap-two cone lemma lifts to **any** integer cap H≥2: an H at depth t forces all initial inputs of its cone to lie in {0,H}. Induct as before, since an H has parents H and 0. The hot parent's cone is made of multiples of H. The zero parent's cone shares all but one input with it. At that extreme unshared input there is just one path to the zero parent; siblings on that path evaluate to multiples of H by closure under absolute difference. Each step changes its residue up to sign, so zero at the parent implies that the unshared input is a multiple of H. The cap leaves precisely the two choices 0,H.

Use the same virtual binary extension to realize the right-column history. A boundary one's initial cone cannot lie in {0,H}, so every containing left cone excludes height H. After one right-hand pulse at time u, all k left columns are therefore ≤H−1 by time u+k and remain so thereafter (the right stays binary). Start again at this smaller cap. At most k right-column pulses can be consumed in [u,u+k). Hence a strip initially bounded by H is guaranteed entirely binary after at most **(H−1)k right-hand ones**, with no delay beyond the endpoint of that pulse window. This improves the earlier polynomial estimate and keeps the same integer-binary boundary hypothesis. It need not be sharp for H>2. More generally, if a certified right input contains H−1 pulses separated by at least k time steps, the last one needs only k further time steps, independently of how many other ones occur. This extension does not furnish a prime column that is known to stay binary.

## Sharpness for every height at dyadic width

If k is a power of two, the linear upper bound (H−1)k is exact at every H≥2. Initialize the distance-k site to H, the k−1 intervening sites to zero, and drive the right boundary by a constant string of ones. The intervening strip is genuinely binary. Over F₂, if F_d(z) is the time generating series at distance d<k, the initial zero and binary update give (1+z)F_d=zF_(d−1), with F_0=1/(1+z). Thus

    F_(k−1)(z) = z^(k−1)/(1+z)^k = z^(k−1)/(1+z^k).

The leftmost site first receives a one at time k−1, then precisely every k time steps. Until it becomes binary it decreases by one on each such input. It reaches height one at time (H−1)k and is still hot one step earlier, although every boundary input has been one. Thus no smaller universal pulse count works. Non-dyadic widths need not be sharp in this bound: for instance direct finite-state replay at height four and width three gives seven, versus the upper bound nine.
