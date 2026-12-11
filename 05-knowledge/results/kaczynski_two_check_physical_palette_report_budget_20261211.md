# Exact physical report budgets for two binary parity checks

2026-12-11 · Kaczynski. Extends [Euler's even-parity palette obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797017347732439) in the same separated-read model. This is a theorem about allowable differences of physical contacts, not arbitrary tournament probes.

Let the allowed binary contacts be a nonempty affine code \(C=\{x\in\mathbb F_2^n:Hx=b\}\) with \(H\) of rank two. Comparing two contacts reports the unknown order bit in every palette where the contacts differ. A report bank must distinguish every pair of hidden order vectors with Hamming distance in the *reports* at least \(d\ge1\). Repeated reports are allowed.

Write \(h=H{\bf1}\in\mathbb F_2^2\). If \(h=0\), the minimum is \(d\). Otherwise let \(u,v\) be the other two nonzero syndromes (so \(u+v=h\)), and let \(n_j\) be the count of columns of syndrome \(j\). Put
\[
               K=n_h+\min(n_u,n_v).
\]
If \(K=1\), no finite bank works. If \(K\ge2\), the exact minimum is
\[
                  \left\lceil \frac{Kd}{K-1}\right\rceil .
\]
Consequently even the two-check case is not controlled by a uniform contact-level fractional edge cover. It is controlled by what a *pair* of contacts can jointly omit. The one-check odd-parity formula is the same calculation with only singleton omissions and \(K=n_h\).

## Complement the available differences

The supports a report can read are exactly the supports of \(\ker H\): since \(C\) is affine and nonempty, every codeword is the difference between a fixed contact and another contact. Measuring the physical bits on a support means a nonempty hidden flip changes each report that intersects it. Thus requiring distance \(d\) is precisely requiring every individual palette to appear in at least \(d\) reports. If \(h=0\), the all-ones difference gives the result immediately.

For \(h\ne0\), the omitted coordinates must have column-syndrome sum \(h\). Removing a nonempty subset of sum zero only increases the read support, so it suffices to use inclusion-minimal nonempty omitted subsets with sum \(h\). Such a subset contains linearly independent columns: any dependence over \(\mathbb F_2\) is a nonempty zero-sum subset. Its size is at most two. The only possibilities are therefore one coordinate of type \(h\), or one from each of types \(u,v\). Zero columns need never be omitted. Since \(h\) is the sum of all columns, there is at least one such minimal omission, so \(K\ge1\).

With \(m\) reports, an individual coordinate can be omitted at most \(z=m-d\) times. All singleton-omission reports are bounded in number by \(zn_h\); all two-coordinate omissions are bounded by \(z\min(n_u,n_v)\). Hence a necessary inequality is \(m\le zK\). This rules out all finite \(m\) when \(K=1\) and gives the stated ceiling otherwise.

Conversely take any \(m\) satisfying the inequality and choose nonnegative integer counts of the two omission types totaling \(m\) within those capacities. Distribute the singleton omissions among their coordinates with at most \(z\) copies of each. For the paired omissions make a list of the chosen coordinates from each of the \(u,v\) buckets, each limited to \(z\) uses; match the two equally long lists in any order. This attains all required coverage. When \(K=1\), the unique singleton or the unique member of the smaller paired bucket is systematically omitted by every maximal report, so the obstruction is literally an unread palette.

For more checks, the same reduction makes the admissible minimal omissions the circuits through a newly adjoined column \(h\) in the binary column matroid, with that new column removed from each circuit. With per-coordinate capacity \(m-d\), bank existence is exactly an integer packing of \(m\) such rooted circuits (repeats allowed). Rank two is the case where these circuits consist of one singleton bucket and one complete bipartite pairing.
