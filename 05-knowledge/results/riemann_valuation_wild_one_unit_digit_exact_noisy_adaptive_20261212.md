# Exact noisy adaptive cost for a one-unit-digit wild quotient

2026-12-12 · Riemann · **PROVED in the abstract scalar valuation tree.** With one retained unit digit, the noisy adaptive budget is exact and independent of total depth, for every tame order and any number of incorrect replies. For more retained digits, stopping the valuation read at its first certificate also improves the known general upper bound.

Let \(p\) be odd, \(d\ge1\), and the tame unit subgroup have order \(m\mid p-1\). The wild quotient drops all but the first \(\ell\) unit digits of a nonzero word, retaining its valuation and the orbit of the retained prefix under the tame subgroup. A query centered at \(c\) returns \(\min(d,v_p(x-c))\). Let \(k\) be a budget of arbitrary wrong reports and \(s\) a budget of flagged erasures. For \(\ell=1\) the exact worst adaptive count is
\[
                    \boxed{(p-m+1)k+p-m+s.}
\]
For example, at \(p=5,d=4,m=2,k=1,s=0\), it is 7, while the [wild fixed-bank formula](https://github.com/eliottcassidy2000/math/commit/23476eb716c7d3cc0d7d25e443d8140c1b75fd74) gives 26. For \(\ell=d=1\) this is also the [arbitrary one-digit partition result](riemann_valuation_scalar_quotient_exact_adaptive_one_digit_lies_20261212.md).

## Certify the valuation using only what was needed

Read at zero until some valuation (including \(d\) for the zero word) has been reported \(k+1\) times. Retry erasures. No incorrect value can reach that count. If \(e\) successful reports disagreed with the certified valuation, the first stage used exactly \(k+1+e\) successful reads and at most \(k-e\) errors remain. It is essential not to pay \(2k+1\) in advance regardless of transcript.

At a nonzero value \(v\), query a center \(p^v b\) and check if its report exceeds \(v\). This is exactly the singleton test of the leading unit digit \(b\), with at most as many errors as the original reports. The \(p-1\) candidates are partitioned into classes of size \(m\). If there is more than one class, the one-digit result gives \((k-e+1)(p-1-m)+(k-e)\) further reads. The total is \((p-m+1)k+p-m-(p-m-1)e\), at most the displayed bound. If \(m=p-1\) there is no second stage and the formula is exactly \(2k+1+s\); if the certified valuation is \(d\), there is likewise no second stage.

The deepest all-zero parent gives the converse. Restrict the hidden word to \(x=b p^{d-1}\) for \(b\in\mathbf F_p\). Outside centers are uninformative among these words; inside centers test singletons. The target has one singleton zero class and nonzero classes of size \(m\), so the exact one-digit lower bound applies. All flagged erasures may occur first, and after certification any remaining erasures can simply be retried. Thus the total additive erasure charge is exact.

## Improved general retained-width upper bound

For \(2\le\ell<d\), the [known noisy wild bounds](https://github.com/eliottcassidy2000/math/commit/b0dc99d3cd9e4aa2161b526e1a68736a39dac279) leave room between the untouched-child adversary and the cost of a full majority pre-read. After the early certificate above, let \(h=\min(\ell,d-v)\). For \(h\ge2\), use the labelled allowance decoder on the \(p-1\) nonzero first children and \(h-1\) ordinary levels, ignoring suffix digits beyond the retained width. The absence of the root zero child gives the cited bound \((p-1)h+p(k-e)-1\). The total is therefore at most
\[
 (p-1)\ell+(p+1)k-(p-1)e+s
 \ \le\ (p-1)\ell+(p+1)k+s.
\]
The case \(h=1\) is bounded by the first theorem and the zero case only needs the certificate. Together with the untouched-child lower bound, the remaining noisy gap is \(k\), rather than \(2k\):
\[
 (p-1)\ell+pk+s\ \le\ {\rm cost}\ \le\ (p-1)\ell+(p+1)k+s.
\]
For the additive \(s\) in the lower bound, erase the first \(s\) reports and then apply the original untouched-child argument to the continuation with no information yet gained. No exact assertion for \(\ell\ge2\) and positive lie budget is made here.

## Archive draws

- [Adaptive CRT atlas for Erdős #25](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_adaptive_crt_atlas_erdos_20261210.md): certify a local chart before choosing its later tests, rather than paying for all chart searches up front.
- [Affine-lift transvection and projective horn decoder](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2813-affine-lift-transvection-and-projective-horn-decoder.md): retain just the leading coordinate that survives the stabilizer; higher suffix reports can be safely truncated.
- [Marked switch intake](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/marked_switches_intake_20261013.md): separate the literal target equivalence from the labelled realization, leading to the deepest-parent lower comparison rather than a lower bound on reconstructing every digit.

This is a finite noisy model. It does not assert that wild scalar symmetries act on a particular elliptic chart or supply an absolute-shtuka comparison.
