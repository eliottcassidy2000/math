# Exact full-count response to reversing a tournament arc

Extend [Paley's mod-eight seam response](https://github.com/eliottcassidy2000/math/blob/42a1c93c3908d92ff1a737993c243447203f66f3/research/chan-pak-odd-mirror-seam-signed-even-path-response.md). If the original arc is v→w, let P+ consist of all simple directed paths of positive even length from v to w in the common digraph with the arc removed; let P− be the analogous paths from w to v. If h counts directed Hamiltonian paths, then the exact **new minus old** count is
```
Δh = 2 Σ_{P∈P+} h(T−V(P)) − 2 Σ_{P∈P−} h(T−V(P)),
```
where h of the empty tournament is 1. This is valid whether or not T is self-converse.

Indeed in the [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) all odd-cycle collections not using the reversed edge cancel. Any old collection using it contains exactly one directed cycle with edge v→w, hence one even path w→v in the common digraph. Sum over everything disjoint from this cycle: the factor for the distinguished cycle is 2, and the remaining cycle collection sum is h of the induced complement. The same argument with swapped endpoints adds the new contributions. This separates the unweighted local response from the extra information needed for exact integer targeting.

## Modulo sixteen at a mirror seam

If an involutive mirror exchanges v,w, then mirror-reversal acts on each of P+ and P− individually. The following quantities are signed, positive direction minus negative:
- F: number of individually fixed even paths.
- M: number of moving mirror orbits of even paths.
- I: sum over fixed paths of the number of intersecting odd mirror-cycle pairs in their complements.
- O: sum over one representative of each moving orbit of the number of nontrivial directed odd cycles in its complement.

Then
```
Δh ≡ 2F + 4M + 8(I+O)   (mod 16).
```
For a moving orbit the two complements are converses, so they contribute the same h and their exact contribution is 4h. Reducing that count mod four gives 4+8 times its odd-cycle count. For a fixed path the complement is even and self-converse: in even order a fixed even-length path cannot exist because its odd vertex set would need a fixed vertex; in odd order a fixed path uses the sole fixed vertex. Use the [even mirror mod-eight formula](https://github.com/eliottcassidy2000/math/blob/1b41287a469c12c0c6d7a758ea6ec89ca09f7252/research/hardy-chan-pak-even-self-converse-mod-eight-cycle-intersection.md), giving 2+8 times its intersecting mirror-cycle pair count. This proves the displayed formula and recovers the unweighted mod-eight rule. In particular the two higher-order statistics are taken in **complements of seam paths**, not in the original tournament at large.

This is an exact counting identity and a low-bit test. It does not give arbitrary exact Chan–Pak targets.
