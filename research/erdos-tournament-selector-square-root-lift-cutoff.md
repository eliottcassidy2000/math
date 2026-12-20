# A square-root modulus cutoff for tournament selectors

For a tournament on n vertices, give every arc gain +1. Let F_m be the maximum number of matched arcs with potentials modulo m, and F_Z the corresponding integer optimum. Then
```text
F_m = F_Z whenever m > 8 sqrt(2n).
```
More precisely, put B=ceil(floor(n²/4)/2) and S=ceil(B/n). It suffices that some t satisfies 0<t<S and m>n/t+4t/S.

This improves [the linear winding cutoff](https://github.com/eliottcassidy2000/math/blob/fe15c5dbd91465e7e3d0400b0c7d0bbe0b8b0702/research/lagrange-tournament-selector-balanced-cut-asymptotic-census.md) to O(sqrt(n)). It is a tournament matching result, not a claim about Chan–Pak or simultaneous optima over all levels.

## Keep the large phases; relocate the light vertices

For m>n the spanning-tree lift from the linear-cutoff proof already applies. Otherwise suppose an optimal matching cannot lift. Some matched cycle has nonzero winding, so all m residues must be occupied. Write a_i for their occupancies and s=max_i a_i. Since m>=3, the edges across each adjacent pair count at most a_i a_(i+1); hence F_m<=s n. On a balanced cut putting the shores at heights 0 and 1 in the better orientation guarantees B matches, so s>=S.

Call a phase light when a_i<=t, and let L be the number of vertices in all light phases. At most n/t phases can be heavy, hence L>=m−n/t. There is at least one heavy phase (s>t) and, under the stated sufficient inequality, at least one light phase. The heavy phase intervals can all be lifted to integer potentials without losing any heavy–heavy match: cut the residue circle at a light phase and read the remaining residues in order.

In the original modular optimum, the total number of matched light–heavy edges is at most 2t(n−L), since every heavy phase has at most two neighboring light phases, each of size at most t. Matching light–light edges is bounded by tL, counting neighboring light phases in cyclic order. Thus at most 2tn matches were incident to light vertices.

Now put each light vertex one integer level above or below the lifted phase of size s, choosing the better of the two positions. Because the graph is a tournament, the two choices match all s arcs to that phase between them. Each light vertex therefore contributes at least s/2 such matches, no two charged matches coincide, and the old heavy–heavy matches remain. The resulting integer count is at least
```text
F_m − 2tn + (s/2)L.
```
It exceeds F_m if m>n/t+4t/S. This is impossible since an integer assignment can be reduced modulo m. Thus an optimum can be lifted.

### A simple bound with no rounding exceptions

Use the integer value s>=ceil(B/n). In fact ceil(B/n)>=n/8: if n is not divisible by 8, rounding up removes the possible deficit 1/(8n) in B/n; if n is divisible by 8, B/n=n/8 exactly. Thus s>=n/8. Choose t=sqrt(n/32). When m>8 sqrt(2n) and m<=n we have n>128, so t<n/8 and the two sides of the inequality satisfy n/t+32t=8 sqrt(2n). The conclusion follows. No lower construction for the order of this cutoff is claimed.
