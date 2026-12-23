# Curvature-efficient five-site graph-phase synthesis

Cycle 48/223, 000033 (source protocol excluded; manifest title only). Continue [bounded-degree arithmetic pulse cost](https://github.com/eliottcassidy2000/math/commit/6fb86d8aeadeb730c167f000205a4b5b2cc83ae4).

## Five-edge trapezoid
Take A,B,C,D1,D2 with only these five weighted edges: AB=1, AD1=R, BC=S, CD1=RS, BD2=1. The underlying graph is a square with one pendant vertex. Then AC mixed matrix consists of rows (1,R,0),(S,RS,0); BC rows (1,0,1),(0,RS,0); C row (0,S,RS,0); D mixed rows (R,0,RS),(0,1,0). Smith lists respectively (1),(1,RS),(S),(1,R). At p with valuations r=v_p(R), s=v_p(S), scale all weights by an integer U with valuation u. Writing H_t(k)=(k−t)_+, CMI has graph profile
g_{u,r,s}(k)=H_u(k)+H_{u+r+s}(k)−H_{u+r}(k)−H_{u+s}(k).
If r,s>0 this increases with unit slope for min(r,s) steps, is flat for |r−s| steps, and declines with unit slope to zero. If either is zero it vanishes identically. It is a single asymmetric-width trapezoid with equal up and down slopes. Four relevant curvature atoms exactly +1 at u,u+r+s and −1 at u+r,u+s (coincident middle atoms count twice).

## Any shape: at most twice the curvature-optimal number of trapezoids
Let f:Z→Z_≥0 be finitely supported and zero at k≤0. Put h(k)=f(k)−f(k−1), c(k)=h(k+1)−h(k), and V=Σ c(k)_+ = (1/2)Σ|c(k)|. If f nonzero, then
ceil(V/2) ≤ minimum number of unit trapezoids summing to f ≤ V−1.
The lower bound holds because a trapezoid has exactly two positive curvature units, and cancellation can only reduce total positive variation.

For the upper bound represent h_+ and h_- as sums of indicator intervals of consecutive integers, using all maximal connected components of their positive integer level sets. Their total number is
I_++I_- = (TV(h_+)+TV(h_-))/2 = TV(h)/2 = V.
Within each run of negative h consume its intervals one at a time, drawing from unused earlier positive intervals. There is enough mass because f≥0 at the END of each descending run and all earlier negative runs have been filled. Match equal-length pieces of one positive and one negative interval, cutting the longer interval when necessary. Every match exhausts at least one original interval and the last match exhausts two, so at most V−1 matches. The positive and negative pieces lie in separated sign runs, hence the integrated h of each matched piece is exactly one g_{u,r,s}: if the positive piece is [l,l+L−1] and negative [t,t+L−1], set u=l−1,r=L,s=t−l≥L. This proves the claim. In particular V=2 forces precisely one trapezoid; V=3 needs exactly two, including nonsymmetric profiles such as f(1)=1,f(2)=2,f(3)=0.

## All primes together
For every exceptional prime p choose a decomposition into m_p unit trapezoids. Pad to m=max m_p by empty entries. One five-site weighted graph per slot realizes a trapezoid simultaneously at every p by choosing R=Π p^r_p, S=Π p^s_p, U=Π p^u_p, with absent entries all zero. Thus in this architecture the exact multi-prime block minimum is max of the individual minima, bounded between max ceil(V_p/2) and max(V_p−1) over nonzero profiles. Compared to earlier singleton intervals, this prices derivative changes rather than the area of f. The logarithmic simple-graph compiler has constant maximum degree ≤6 (original square-plus-leaf degree ≤3, two connections per weighted neighbor; auxiliaries degree≤5). Since each slot's total log weight is O(Σ_p K_p log p) over its active primes, where K_p is maximum support depth plus one, the number of sites is O(Σ_p K_p V_p log p). A matching order for single trapezoids follows from the previous curvature-minor bound; no general optimality in unrestricted graphs is claimed. The improvement from O(K³ log p) pointwise-pulse compiling of a depth-K tent to O(K log p) is genuine.

## Archive roots
- [Ferrers positive strips and negative jump atoms](https://github.com/eliottcassidy2000/math/commit/2e570f3620f25f0bd79b32475529e40a6dc324bb): decompose second differences rather than re-read every cell.
- [Spectral budget curvature shoulder](https://github.com/eliottcassidy2000/math/commit/9ecee466c4f0982abdc61a975c7f126caeb927c9): the affine span and nonlinear correction have different resource prices.
- [Fixed integer mass closed-clock sharp curvature](https://github.com/eliottcassidy2000/math/commit/c54200bf3b2fc681c143da4f57325f3dcd18a4ec): transferring equal signed mass on actual named intervals, as here.
- [Peer dyadic vote transpose](https://github.com/eliottcassidy2000/math/commit/a7b800c1b5fd1189d787a5d686017bb7db23a7f4) is in fact the named triangle multiplication dictionary; the analogous distinction here is between preserving counts of derivative pieces and mere support.

Pure finite arithmetic graph model, not absolute-shtuka existence or an open-problem proof.