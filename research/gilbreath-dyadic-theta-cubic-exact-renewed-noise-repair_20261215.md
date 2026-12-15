# Exact renewed-noise budgets on the physical dyadic theta and cubic chains

The [balanced literal theta](https://github.com/eliottcassidy2000/math/blob/609de95c551554acfefd74984d23c70268eb05d1/research/gilbreath-even-depth-tripod-exact-fresh-parallel-repair.md) has an optimal *truthful* repair bank on every branch, including the even-depth cases. The [aligned cubic panel](https://github.com/eliottcassidy2000/math/blob/5870aadd01d35e83f53f923041f371fe700d785c/research/gilbreath-aligned-gray-deletions-exact-chain-repair_20261215.md) has the same exact per-chain property. These particular constructions also attain the [unrestricted renewed-noise bound](https://github.com/eliottcassidy2000/math/blob/1cd2ed027f85c59b3aba978378ee0cc39a991ff5/research/gilbreath-cyclic-repair-exact-fresh-noise-packing.md) **using only literal dyadic cells**, for every error and erasure budget, when final rereads are allowed.

The model has two genuinely separate stages: the first panel's one bad answer has already been spent giving the fault class. Then the final *parallel* bank must tolerate up to \(e\) new bad answers and \(u\) flagged erasures of its own. Let \(d=2e+u+1\), \(t\ge2\) the size of this fault class. Its exact final budget for these panels is \(\lceil dt/2\rceil\).

## Add one original cycle for every two units of distance

A class of \(t\) series edges contracts to a cycle on \(t\) boundaries. The signatures of neighboring suspects differ exactly on comparisons incident to their common boundary. Thus a distance-\(d\) bank needs degree at least \(d\) at every boundary, and hence at least \(\lceil dt/2\rceil\) comparisons.

Reread the \(t\) original panel edges of this cycle once as a new bank. Each edge was a legal physical comparison already. Under any two candidate faults, the tapes differ on a nonempty proper cyclic interval of the boundary vertices. The cyclic edge bank distinguishes them in exactly two positions, the two cut edges of that interval. This uses the original rows as **fresh reads**, not their possibly corrupted old values.

If \(d=2s\), repeat that bank \(s\) times: distance \(2s\) for \(st\) reads. For \(d=2s+1\), add the panel's known optimal truthful bank of \(\lceil t/2\rceil\) legal comparisons: distances add for concatenated banks, giving cost \(st+\lceil t/2\rceil\), as required. All batches can be selected before any follow-up answer. In particular this works for the asymmetric theta as well as the symmetric prism, since the extension uses only the original branch edges and the existence of its sharp distance-one bank.

## Panel choice now depends on the renewed budget

For the balanced theta with \(N+1\) first reads and \(N=2^m\ge16\), the worst class has \(t=\lceil (N+1)/3\rceil\). The exact branch-combined cost on this panel when a nonzero syndrome occurs is \(N+1+\lceil d\lceil(N+1)/3\rceil/2\rceil\). For larger \(N\), using cubic fibers gives a different tradeoff. Put \(s=v/2\) for the first-panel surplus of the \(v\)-vertex prism core and let \(\ell=N/v\). The tripod construction has largest class \(t\le 2\ell/3+3\). Hence the total is bounded by
\[
 N+s+\frac{dN}{6s}+O(d).
\]
For fixed \(d\), choose the admissible power-of-two \(s\) closest on the log scale to \(\sqrt{dN/6}\). For all sufficiently large \(N=2^m\) this is admissible and the factor in the two-term overhead is at most \(3/(2\sqrt2)\), giving \(N+\tfrac12\sqrt{3dN}+O(d)\). The unrestricted **connected bridgeless** cubic-core argument replaces the first-panel largest-class bound by \(\lceil(N+s)/(3s)\rceil\), so its leading square-root overhead is exactly \(\sqrt{2dN/3}\); this does not prove a sharp global dyadic constant.

For example, with \(N=512\) and one renewed arbitrary error (\(d=3\)), the literal ladder tripod at \(s=16,\ell=16\) uses \(528\) initial reads, has maximum class \(13\), and needs \(20\) repair reads: \(548\) total. The connected bridgeless unrestricted benchmark is \(545\) (for example \(s=16\) and maximum class \(11\)). Unlike the distance-one theta theorem, the amplified bank here explicitly allows repeats. There is no renewed-noise claim for an undiagnosed first lie, or for arithmetic integer-gap recovery.
