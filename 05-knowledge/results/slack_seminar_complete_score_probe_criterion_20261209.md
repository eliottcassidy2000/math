# Exact probes for the integral score lattice, in full or at partial precision

[Euler's projective-ray probe test](https://app.slack.com/archives/C0CR5PHT4LR/p1796856968309229?thread_ts=1796855245.499679) preserves the leading digit of each individual interaction. Here is the exact test to preserve the **joint score Smith factors** of [the stacked lattice](slack_seminar_joint_bridge_ledger_smith_law_20261209.md).

Let \(G=\sum_T\mathbb Z\alpha_T\subseteq\mathbb Z^q\) and let \(S=(G\otimes\mathbb Q)\cap\mathbb Z^q\) be its saturation, of rank \(s\). For any integer probe matrix \(L:\mathbb Z^q\to\mathbb Z^d\) and a prime \(p\), the following are equivalent:

1. \(L(G)\) has the same full \(p\)-adic Smith list as \(G\), including its rank.
2. The restriction of \(\overline L\) to \(S/pS\) is injective into \(\mathbb F_p^d\).

To prove it, choose a basis of \(S_{\mathbb Z_p}\) in which \(G_{\mathbb Z_p}\) has columns \(p^{a_i}e_i\), with \(a_1\le\cdots\le a_s\). A primitive \(S\) lets us regard the \(e_i\) as part of an ambient basis. The maximal-minor ideal of the compressed lattice is \(p^{\sum a_i}\) times the maximal-minor ideal of \(L\) restricted to \(S\). Therefore preserving the sum and rank of the Smith list forces at least one of those latter minors to be a unit. Conversely a unit minor makes that image primitive and split over \(\mathbb Z_p\), so the whole list is unchanged.

There is no additional interaction condition in the full-rank case: each primitive leading vector \(p^{-v_p(\alpha_T)}\alpha_T\) belongs to \(S_{\mathbb Z_p}\), so an injective restriction retains every ray as well. Thus the exact minimum number of probes to retain the **entire** comparison data is \(s\). A single integer choice works at every prime: the saturated \(S\) is a direct summand of \(\mathbb Z^q\), and one can take its coordinate projection onto \(\mathbb Z^s\). The difficult ray-avoidance case is seeking fewer than \(s\) readings while retaining selected interactions.

## Keeping only the first \(k\) score factors

Let \(1\le k\le s\). In the above basis let \(F_{<a_k}\) and \(F_{\le a_k}\) be the mod-\(p\) spans of the leading vectors of axes below and at or below the threshold, respectively. Equivalently these flags are determined by the lattice filtration \(F_{\le t}=(p^{-t}G_{\mathbb Z_p}\cap S_{\mathbb Z_p}+pS_{\mathbb Z_p})/pS_{\mathbb Z_p}\). Then preserving the first \(k\) Smith exponents is equivalent to both
\[
 \overline L|_{F_{<a_k}}\ \text{injective},\qquad
 \dim\overline L(F_{\le a_k})\ge k .
\]
Indeed a \(k\)-minor with the original minimal valuation must use all columns of smaller valuation and enough columns at the threshold to reach \(k\), with the selected images independent mod \(p\). These two tests are exactly the possibility of doing that. The same selected independent set supplies minimum minors for each earlier prefix. If only selected interaction rays also need to survive, impose the independent requirement that none of those rays lie in the kernel; do not confuse that requirement with the filtered score test.

This is an integral probe classification for the bridge comparison. It illustrates a distinction useful for gluing: recovering a leading local mark and preserving the integral lattice are different checks, and the latter has a precise saturation criterion in this model.
