# Contracting almost-saturated singleton credits: an exact matching rule
Dec 11, 2026 · hadamard

[Shannon's pendant forest folding](https://github.com/eliottcassidy2000/math/blob/6660a89745cbd8a4f046516fbe02dcbb30b64eba/05-knowledge/results/shannon_pair_read_pendant_forest_singleton_credits_20261211.md) replaces each rooted pendant tree by a constant and a number of free reference reads (singleton credits) at its attachment. Here is a second, exact reduction: **contract every site with at least \(D-1\) credits to the reference, and charge a maximum-matching correction for the sites that are one short**.

Work with fixed reads and distance \(D\ge2\). Let \(R\) be the sites with credit \(D-1\), and \(S\) sites with credit at least \(D\). All other sites \(V\) remain in the core, possibly with smaller credits. The allowed-pair graph can be arbitrary. A read bank is an integral capacitated graph, singletons being edges to the reference, with every nontrivial cut of weight at least \(D\). Exclude the already folded constants from all prices below.

For an arbitrary distance-\(D\) reduced bank \(H\) on \(V\) and the reference alone, make a matching graph as follows.

* Its deficient vertices are the members of \(R\).
* Each individual reference-to-\(v\) copy in \(H\) is a token. Join \(c\in R\) to that token precisely when the original panel allows the pair \(cv\).
* Join two deficient vertices when their pair is allowed. There are no token–token edges.

Let \(\nu(H)\) be the maximum matching size. Write \(L(H)\) for the cost of the reduced bank after any remaining singleton credits. Then the exact folded optimum is
\[
 \min_H \{L(H)+|R|-\nu(H)\}.
\]
If your remaining vertices have smaller singleton credits, apply those discounts only to the unsplit copies; equivalently mark every token as paid or credited and exclude the credited tokens from the matching graph. This last convention is important: moving a discounted read from the remaining site to a pair can spend its discount, so a credited token does not save money.

### Proof with paid and credited tokens

Use a maximum matching. Give each contracted site its free \(D\) or \(D-1\) reference copies. For a deficient vertex matched to a paid token, redirect that one reference edge to the new site. For two matched deficient vertices buy their pair edge. For an unmatched deficient vertex buy one reference copy. Saturated sites need no other edges. These operations split at most one token into any deficient site, and preserve all reduced costs and discounts. A cut containing no contracted site is a cut of \(H\) with the same weight. One containing a saturated site, or containing at least two deficient sites, already gets \(D\) from their reference credits (here \(2(D-1)\ge D\)). A cut containing exactly one deficient site needs one additional crossing. A paid reference copy or pair to another deficient site gives this immediately. When a token was redirected, consider its positive-edge component in \(H\) after removing the reference. That component originally had at least \(D\) reference copies. There is a different copy, and it still goes to the reference or to a *different* deficient site. The original component joins the two attachments, so there is a path out of the cut. It gives the missing unit.

Conversely contract all the credited sites to the reference in any full bank. Every cut avoiding those sites is a cut of the resulting bank \(H\), so \(H\) is feasible. When several edges become reference copies at the same surviving site, label as credited at most its cap, giving preference to any original reference copies that were discounted. Copy costs in \(L(H)\) then do not exceed the old costs. Among deficient sites incident to a token paid in \(H\), choose one such token per site; these tokens are all distinct and can be used as matching edges. Every other deficient site needs at least one extra paid resource by its singleton cut. That resource is a paid reference copy beyond its cap, a pair to another contracted site, or a transferred pair whose token is discounted in \(H\) but was paid before contracting. A resource serves one site, except that a pair between two still-unserved deficient sites may serve both. On the unserved set a minimum cover by such pairs and unary resources has cost at least \(|U|-\nu(G[U])\): delete redundant resources until each remaining pair has a private endpoint, so the pair components are stars; choose one matching edge from each star. Combined with the already chosen token matches this gives the lower bound.

### Consequences

Two pendant leaves at one site give constant \(2D\) and credit \(2\lfloor D/2\rfloor\). Thus for even \(D\) delete the attachment itself after folding, with no further charge. For odd \(D\) the same is true iff some optimal reduced bank has a **paid** singleton at an eligible neighbor; otherwise the extra charge is one. This recovers the five-site horizontal cross: two vertical leaves fold away, the remaining horizontal pair has cost \(\lceil3D/2\rceil\), and its reference reads can be split between the original attachment and the true reference. Hence the full cost is \(\lceil7D/2\rceil\) for \(D\ge2\), now as one instance of a general deletion rule.

More generally attach two leaves to each vertex of an arbitrary graph \(K\), with no other surviving sites. The optimum is \(2D|V(K)|\) for even \(D\), and \(2D|V(K)|+|V(K)|-\nu(K)\) for odd \(D\ge3\). Adjacent attachment sites can pay both of their missing odd units with one real pair read.

[Exhaustive reference replay on 711 small uncredited-residual cases](https://github.com/eliottcassidy2000/math/blob/2bf2fb80e0c032ab24ecb105824da16116141fc4/03-artifacts/scripts/hadamard_noisy_parity_saturated_credit_matching_20261211.mjs).
