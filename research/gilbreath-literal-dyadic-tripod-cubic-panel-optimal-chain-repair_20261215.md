# Literal dyadic cubic panels with optimal parallel repair inside each chain

The [unrestricted cubic-core benchmark](https://github.com/eliottcassidy2000/math/blob/f80347f13561a16545229a340b6affbc2e3c4f61/research/gilbreath-unrestricted-two-batch-bridgeless-panel-optimal-series-core.md) leaves a geometric question: can the first panel and the repair both use literal dyadic strides? Yes, within a small penalty. For \(N=v\ell\), both powers of two, \(v\ge8,\ell\ge8\), the construction below uses \(N+v/2\) distinct first reads and at most \(\ell/3+2\) repair reads. Each specific fault class is repaired in exactly the unrestricted optimum for that class. The same construction for \(v=2\) gives a literal balanced-up-to-one-repair-read theta. Here one erroneous answer is allowed and *rereads are permitted*; the repair uses one named reread.

## Replace each core site by the same dyadic tripod

Take two matched Gray cycles on the \(v\) high labels (the prism), with alternate cycle edges colored A/B and the matching C. The ordinary cube implementation makes every high edge change exactly one index bit. The prism has edge connectivity three: a cut splitting both cycles has at least four edges; one splitting a single cycle has at least two cycle edges and a matching edge; whole unequal layers cut the entire matching. This is also the [cycle-times-edge case of Cartesian edge connectivity](https://doi.org/10.1016/j.disc.2005.11.010). For \(v=2\) substitute a three-parallel-edge core with one edge of each color.

Let \(\ell=2h\), \(j=\lfloor h/3\rfloor\). For each high label \(g\), its low indices \(0,\ldots,2h-1\) represent physical indices \(g\ell+u\). Think of low indices \(0,\ldots,h-1\) as the top row and \(h,\ldots,2h-1\) as the bottom. Make \(j\) the center and use paths:
- A: along the top to 0, down to \(h\), then along the bottom to \(h+j-1\);
- B: along the top to \(h-1\);
- C: down to \(h+j\), then along the bottom to \(2h-1\).

They have respective lengths \(2j,h-1-j,h-j\), at most \(\ell/3+1\), and meet only at the center. They cover the fiber. Every step has span 1 or \(h\). Join the port for each core-edge color to the corresponding port in its neighbor fiber; equal low indices make this span exactly a power of two too. Thus the comparison graph is the given core with each colored edge subdivided into a symmetric two-arm chain. There are \(v(\ell-1)+3v/2=N+v/2\) initial reads. The parallel core at \(v=2\) still gives distinct physical comparisons, because the three ports differ.

## One batch identifies the fault in a whole chain using dyadic reads

The [series-class syndrome](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md) either finds a consistent word (no lie on a bridgeless panel) or identifies one chain. The core's edge connectivity rules out a two-edge cut using different chains, so there is exactly one such class. Every final answer is now truthful.

A chain of two \(a\)-edge arms and their central link has \(2a+1\) suspects. For each equal position \(k=0,\ldots,a-1\), counting up from the ports, compare the corresponding low vertices in the two fibers. These nested tests have legal spans and the \(k=0\) read simply repeats the central link. XOR the new comparison with the old reported path sum between the two vertices: the resulting bit says whether the lie was in that middle interval. These \(a\) comparisons recover the distance from the link (including zero), but not which arm.

One more comparison reads the port of the first fiber against a vertex in another arm of that same fiber. Legal choices by color are
\[
(h+j-1,h+j),\quad (h-1,2h-1),\quad (2h-1,h-1).
\]
The old tree path between the indicated vertices runs from the port to the center and out through the other arm. Its parity disagrees with the fresh read exactly when the lie was in the first arm. This resolves every remaining pair, and all \(a+1\) repair queries were chosen in parallel. The cyclic signature bound for \(2a+1\) possible fault edges in the unrestricted repair model is \(\lceil(2a+1)/2\rceil=a+1\), so the dyadic geometry has **no extra repair cost on these classes**. The arms, dyadic spans and all these signature partitions were replayed through fiber length 2048. All comparisons are nonwrapping.

## Scale, and what is still missing

For \(N=2^{2m}\) take \(v=2^m,\ell=2^m\). The total is at most \(N+(5/6)\sqrt N+2\). For \(N=2^{2m+1}\) take \(v=2^m,\ell=2^{m+1}\); the coefficient becomes \(7/(6\sqrt2)\). The unrestricted bridgeless benchmark is \(N+\sqrt{2N/3}+O(1)\), so the construction is close but does not establish the sharp dyadic leading constant. At \(N=512\) it gives **532** reads (520 initial, at most 12 repair), one above the unrestricted optimum 531. For \(v=2\), \(N\ge16\) a power of two, the first panel uses \(N+1\), and the final budget is exactly one above the unrestricted theta optimum \(\lceil (N+1)/6\rceil\) for this tripod placement: use \(h\equiv1\) or \(2\bmod3\) in the arm formulas. This is a strict improvement over that earlier audit panel's \(N/4\) repair for sufficiently large \(N\), with no claim that the last one-read gap is necessary.

The queries correspond to sign comparisons in actual prime half-gap difference rows at powers of two minus one. They reconstruct a binary tape, not an integer-height frontier or a forced prime mismatch.
