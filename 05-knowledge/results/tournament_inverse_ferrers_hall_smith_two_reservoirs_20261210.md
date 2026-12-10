# Two adjacent reservoirs recover a Ferrers degree profile from unmarked Smith counts

December 10, 2026. [Ferrers extremality](tournament_hall_smith_ferrers_compression_extremal_loss_20261210.md) and the [nested Hall walk](tournament_ferrers_hall_smith_catalan_and_ramp_walk_20261210.md) give the forward map. The inverse is triangular too. Neither a marked basis nor a named partner read is needed: two ambient Smith spectra at the same swap order, with reservoir sizes differing by one, recover every marked degree below that order. That degree cutoff is sharp within the Ferrers family.

Let the \(s\) marked neighborhoods be nested prefixes of \(m\) named outside core labels, with histogram \(t_d=\#\{v:|B_v|=d\}\), \(0\le d\le m\). The counts \(m,s\) are known. Let
\[
 I(z)=\sum_k f_k z^k
\]
be the Hall independence polynomial of the outside chart. Use an untouched core reservoir of size \(R\ge2r+1\), with the anchor in it. From the [Hall–Smith formula](tournament_hall_smith_loss_tutte_and_overlap_polynomial_20261210.md) the unmarked Smith spectrum at swap order \(r\) gives
\[
       [z^{r-2j}]F_R(z)\quad(j\ge0,\ r-2j\ge0),\qquad
       F_R(z)=(1+z)^{R-1}I(z).
\]
For \(j\ge1\) these are the cumulative surviving binary slots. The \(j=0\) coefficient is the rank, obtained by subtracting the free defect from the known ambient dimension. No labeling of individual Smith slots is used.

## One spare seat exposes the other parity

Adding one unused reservoir label leaves all actual marked neighborhoods unchanged and gives
\[
                           F_{R+1}(z)=(1+z)F_R(z).
\]
Subtract same-parity coefficients between the two charts:
\([z^k](F_{R+1}-F_R)=[z^{k-1}]F_R\).
Together the two spectra therefore give **every** coefficient of \(F_R\) through degree \(r\), not just the parity of \(r\). Dividing by \((1+z)^{R-1}\) as a formal series recovers \(f_0,\ldots,f_r\) exactly. The division is triangular with unit constant term; it costs no information or arithmetic precision.

## Recover one degree at a time

Suppose \(t_0,\ldots,t_{d-1}\) have been recovered. Ignore all Ferrers constraints of capacities \(d\) or larger and let \(A^{<d}\) count the \((d+1)\)-sets permitted by the known constraints on the entire outside ground set. This is computable from the smaller profile by the same slack transfer, treating all unknown higher marks as free labels. Degrees above \(d\) impose no new condition on a set of only \(d+1\) labels, so \(A^{<d}-f_{d+1}\) is exactly the number of sets first forbidden by the degree-\(d\) prefix constraint.

That prefix consists of the first \(d\) core labels, all earlier marks, and the \(t_d\) new degree-\(d\) marks. A \((d+1)\)-set violates its capacity exactly when the set lies entirely in the prefix. Any such set passing earlier constraints must contain at least one new mark. Indeed if the largest earlier degree is \(e<d\), the earlier prefix contributes at most \(e\) labels, and only \(d-e\) extra core labels are available; if there are no earlier marks, there are only the \(d\) core labels. Put \(a_\ell(d)\) equal to the number of earlier-feasible \(\ell\)-sets among the first \(d\) core labels and the earlier marks. Thus
\[
 A^{<d}-f_{d+1}
       =\sum_{j=1}^{d+1} \binom{t_d}{j}\,a_{d+1-j}(d).
\]
The right side is strictly increasing in the nonnegative integer \(t_d\), since \(a_d(d)\ge1\) (reserve all \(d\) core labels and select no marks). This proves unique inversion by induction, including \(d=0\), where it simply counts loops. Consequently the first differing degree \(d\) in two Ferrers histograms gives their exact first differing coefficient, at \(d+1\); more degree-\(d\) marks mean a strictly smaller coefficient there. Higher-degree changes cannot be read through degree \(d\) at all. This explains why allocation comparisons can be lexically definite at the first difference yet reverse at later Smith layers, as in the [two-star transfer example](https://app.slack.com/archives/C0CR5PHT4LR/p1796876185890039).

It follows that two adjacent reservoirs at order \(r\) recover \(t_0,\ldots,t_{r-1}\) (within the actual range \(0,\ldots,m\)). If \(r\ge m\), the whole histogram follows: when \(r=m\) the final \(t_m\) is the known total \(s\) minus the rest. With data only through order \(r\), genuinely different histograms supported in degrees at least \(r\) can be identical at every such test.

## A different compression: one large reservoir and one exact rank

If changing reservoirs is expensive but adding many untouched labels is cheap, the same coefficient problem admits a single scalar read. Put \(B=(m+s+1)^r\) and choose an integer \(R>r(B+2)+1\). The order-\(r\) rank is
\[
             [z^r]F_R(z)=\sum_{a=0}^r f_a\binom{R-1}{r-a}.
\]
After recovering the earlier \(f_a\)'s, divide the remaining rank by \(\binom{R-1}{r-a}\) and take its integer part. All later terms together have size smaller than that one unit: each \(f_b\le B\), and successive binomial weights shrink by a factor at most \(q=r/(R-r)<1/(B+1)\), so their normalized sum is at most \(Bq/(1-q)<1\). This recovers \(f_0,\ldots,f_r\) from one exact rank. The information has not become free: this variant pays with a polynomially large reservoir at fixed \(r\), whereas the two-spectrum variant needs only one extra untouched seat beyond the original chart.

The inverse identifies a Ferrers histogram up to relabeling, not an arbitrary transversal presentation. Its feasibility follows from the nested prefix hierarchy: no deeper degree can distort a shallower coefficient before it is first tested.
