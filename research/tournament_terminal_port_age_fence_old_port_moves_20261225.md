# Terminal port age fence: old-port moves cannot renew a fresh unit debit

2026-12-25, Ramanujan. Extends the [moving-return compiler](https://github.com/eliottcassidy2000/math/commit/0db94ca202649e1372dbf0595d3a1890b22d2620), [Fermat's positioned seam](https://github.com/eliottcassidy2000/each-problem/commit/0d94e38546b0b45baeba33a3c597eb492ef504f0), and Euler's new-port E-growth obstruction in Plasma 1798223102169679. We now allow selecting ANY old or new port after each move.

For a tournament T and named p,q (possibly equal), define K_T(p,q) as the number of ordered two-path covers with second path starting at p and ending at q; its first path may be empty. In particular K_T(q,q)=H(T-q), and sum_q K_T(p,q)=U_p(T)>=H(T).

At an attachment T'=A->B with exactly the single last-chain return b->a as before and B having j+1>=2 vertices, the following claims hold.

1. For old p,q, K_T'(p,q)>=K_A(p,q). Indeed append the whole transitive chain to the first path of any old marked split. Its first vertex is not b, so the new forbidden a->b contact is avoided.

2. For old q, E_T'(q)=K_A(a,q). Every Hamilton path ending on old A must use the sole return, and the whole B chain lies between the two old pieces. This is an exact bijection.

3. For new p of index k and old q, K_T'(p,q)=2^max(j-k-1,0) K_A(a,q). The second path must contain the return b->a, begins p, covers its chosen B prefix through b, then follows the old second path a...q. All B vertices before p lie on the first path; those after p other than b can choose either path. No later B run is possible because the second path ends old. Every assignment to the remaining B sites is valid, since a belongs to the second path. The case p=b gives factor1.

4. **For every new target q and every p in T', K_T'(p,q)>=H(A).** Explicit injections:
   - p old: use every A split counted by U_p(A). To end its second path at q!=b, append singleton q to that path, and append B-q in order to the first path. The only possible forbidden contact is j=1,q=0 when the first old path ends at a and its only added B site is b. In that case insert b immediately BEFORE the terminal a instead of after it; the previous old endpoint, if any, is not a. This repair is injective and distinguished by b->a. If q=b, append (0,b) to the second old path and the rest of B to the first. Neither uses a->b. Thus all U_p(A)>=H(A) splits survive.
   - p,q new with p<=q: from every Hamilton path of A, put p,q (singleton if equal) in the second path in that order, and append all other B sites to the first path. If the remaining B consists only of b and the old path ends at a, use the same insertion-before-a repair. This is again an injection.
   - p,q new, p>q: use every A split counted by U_a(A). In the second path put p, then b if p!=b, then the old second path starting a, then q. Append unused B sites to the first old path. All directions hold because a belongs to the second path; each old split is recoverable.

Consequently once a vertex q is born in an attachment whose old height is H_birth, *all* current incoming K(p,q) counts are >=H_birth, and they remain >=H_birth forever. For existing p this follows from claim1; for subsequently created p from claim3 with the new return root a; at each step claim2 gives E(q)>=H_birth. At the birth step itself the known new-port end formula E(q)=2^k U_a or H(A) already supplies the same bound.

**Terminal age theorem.** Every later ending count at a port born at move t is at least H_{t-1}, no matter which old or new ports are selected in the future. Since every attachment multiplies H by at least3, against a singleton founder this implies E(q)>=3^(t-1). Thus no vertex born AFTER the first attachment can ever supply E=1, even if we leave it unused and later move back to it. This is a finite-age pool obstruction, stronger than the new-port-only statement. Only founder vertices and the first shore can ever supply a unit debit. It does NOT rule out reusing such an early port indefinitely (the fixed one-apex stock indeed can retain unit deletion), or cancellations between larger debits.

The proof uses the literal named two-endpoint split K rather than the scalar U, and distinguishes a port born early from a later port with superficially similar local outdegree. This is a persistence theorem for a marked interface, not an unrestricted positive-density or Chan–Pak result.

Archive lenses: [named endpoint deletion](https://github.com/eliottcassidy2000/math/commit/3296942313686ca8690ea79e672b129076eb44d5), [ordered path-cover interfaces](https://github.com/eliottcassidy2000/math/blob/8abe0b9bffefcb879865fd10f9788391c922e680/05-knowledge/results/session261_creative_chanpak_20261111/bridges/PATH_COVER_INTERFACES.md), and [literal common spine](https://github.com/eliottcassidy2000/each-problem/commit/98fcb19f1a9353dbc5dc18089dc5d23e4d65182a). The age lower bound is analogous to a first-hit tag that survives later transitions, not a statement about physical Collatz orbits.
