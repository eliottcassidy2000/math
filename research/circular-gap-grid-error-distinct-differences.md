# Height-free max-gap grid error from distinct relative frequencies

For distinct integer speeds \(v_i\) let \(G(t)\) be the largest circular gap of \(\{v_i t\}\). Fix \(a=1/P\), \(P\ge2\), and \(\delta=1/(PQ)\). The [shifted sector bank](https://github.com/eliottcassidy2000/each-problem/commit/9601c3c79d3978eac227c24dc3bb8ac3962bbada) takes Q equally spaced sector-grid shifts in the phase circle of length \(1/P\), and detects times at which one sampled grid has an empty sector. It has no false positives off boundary times, and cannot miss a gap \(>a+\delta\).

Let \(\mathcal D=\{v_j-v_i:i\ne j\}\) be the set of distinct signed differences. On the time circle every deterministic offset has missed mass at most \(|\mathcal D|\delta\). A single globally uniform offset in \([0,\delta)\) has **expected** missed mass at most \(|\mathcal D|\delta/2\). In particular some deterministic choice of offset achieves the latter bound for this speed set. For consecutive speeds, the distinct-frequency count is \(2(k-1)\), not \(k(k-1)\) for k speeds.

On any time layer U which is a union of J intervals of total length L, the deterministic and randomly offset expected bounds respectively are
\[
 \delta\sum_{d\in\mathcal D}\min(1,L+J/|d|),\qquad
 \frac{\delta}{2}\sum_{d\in\mathcal D}\min(1,L+J/|d|).
\]
The whole-circle bounds also hold on arbitrary measurable U. A known subset of differences containing at least one maximizing oriented gap owner at every time in U can replace \(\mathcal D\) here. Divide by L for a conditional bound, which need not be small on very short layers. This refines the peer's indexed-pair deterministic bound without requiring a height-dependent mesh.

## Proof

For almost every time, a maximizing oriented gap has length \(\{dt\}\) for some \(d\in\mathcal D\). A missed time belongs to the union of strips \(\{dt\}\in(a,a+\delta)\), ignoring endpoint null events. Each nonzero integer d is uniform in relative phase over one time circle. Deduplicating d before the union bound proves the first estimate.

Fix a time with maximum gap excess \(\eta>0\). The maximizing gap produces an interval of offsets of length \(\eta\) certifying an empty sector. Modulo grid spacing \(\delta\), a uniform offset hits that interval with probability \(\min(1,\eta/\delta)\). Other gaps can only help. The conditional miss probability is therefore bounded by a sum over distinct d of \(f(\{dt\})\), where \(f(s)=1-(s-a)/\delta\) on \((a,a+\delta)\) and zero outside. At least one maximizing difference supplies the necessary term. Each triangular term has mean \(\delta/2\). Use Fubini with the **same** random offset for all times t; no independence across t is needed. The triangular bound is exact for a configuration with a single certifying gap of excess in \((0,\delta)\), but the many-time integrated bound need not be sharp.

For either the strip or the triangular weight let b be its mean on one period. On a time interval, remove complete periods of the relative phase \(dt\). The residual integral lies between 0 and \(b/|d|\), as does its mean contribution, so the error on J intervals is at most \(Jb/|d|\). Positivity also bounds the mass on U by the whole-circle mass b. This proves the restricted bounds.

Archive lenses: [persistent shifted phases of a diamond grid](https://github.com/eliottcassidy2000/math/blob/ee8db5aac146cd06bd432f44fe8d3ddf10c324e5/research/weil-erdos935-refining-grid-sharp-persistent-phase.md) separates resolution from alignment; [canonical interval merge](https://github.com/eliottcassidy2000/math/commit/68d4086cb9d725e72f8efbfbe2b4eb88024a9902) motivates keeping the actual time windows; [collar-invisible interior speeds](https://github.com/eliottcassidy2000/math/blob/ee8db5aac146cd06bd432f44fe8d3ddf10c324e5/research/lonely-runner-all-order-collar-invisible-interior-speeds.md) separates a local phase estimate from the global event. No general Lonely Runner or high-layer bound follows.
