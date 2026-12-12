# Frankl 161: every tagged x-free matching row contains both other tight marks

**Conditional branch exclusion.** In the same stabilized, antichain-normalized, no-triple, split/both-vary four-active matching branch as [the tagged tight-slice cut](frankl161_matching_tagged_tight_slice_exclusion_erdos_20261212.md), every \(x\)-free row bearing a witness must contain **both** \(y\) and \(z\). This excludes the remaining unilateral tagged-slice subbranches at all \(15\le n\le20\), in addition to the previously excluded ground sizes and bilateral case. It does not exclude the remaining matching case or raise the proposed 161 lower bound.

The key is to compare the number of \(x\)-free rows missing *both* tight marks forced by the two degree equalities with the maximum such rows that the leftover \(00\) shadow budget can support. There is no need to split the scarce shell-overlap cases by ground size.

## 1. Paid counts and the required x-free zero-tight slice

Assume for contradiction that a witness-tagged \(x\)-free row omits \(z\), with \(y\) and \(z\) interchangeable. Write \(L\) for the 81 original \(x\)-free rows and \(H\) for the 80 projected \(x\)-bearing rows. In the active matching slots \(e,f\), the **union of the entire \(z\)-omitting slice of \(L\)** contains neither full edge by the prior tagged tight-slice argument. This includes every row of \(L_{00}\), where the subscript marks the absence of both \(y,z\). Thus all these rows use at most one fixed endpoint of \(e\) and one fixed endpoint of \(f\) across the whole slice, not just separately in each bank.

Reserving disjoint rows as in §§1–3 of the [prior cut](frankl161_matching_tagged_tight_slice_exclusion_erdos_20261212.md), the guaranteed charges in \(H\) are:
- the \(n\) shell rows;
- four witness-free complete \(x\)-edge lifts;
- nine tagged \(00\) matching packets (active mask \(e,f,T=e\cup f\), inactive trace empty, witness tag \(u,v,uv\));
- at least 26 new \(10\) rows, at least 11 new \(01\) rows and at least nine new \(11\) rows, after their shell overlaps are removed.

These are joint row counts, not incidences counted as extra rows. They leave at most \(B=21-n\le6\) unpaid \(H\) rows. The distinct paid rows contribute at least
\[
  \deg_H(y)+\deg_H(z)\ \ge\
    2(n-1)+4+26+11+2\cdot9=2n+57.
\]
The first term is the shell, and the four witness-free edge lifts contribute at least four incidences total in either admissible tight-mark profile. Using \(\deg_{\mathcal F}(y)=\deg_{\mathcal F}(z)=80\), we get \(\deg_L(y)+\deg_L(z)\le103-2n\). Since
\[
   \deg_L(y)+\deg_L(z)=81-|L_{00}|+|L_{11}|,
\]
one necessarily has
\[
                         |L_{00}|\ge 2n-22.                   \tag{1}
\]
No assumption about the size of \(L_{11}\) is needed; dropping it weakens the lower bound.

## 2. The remaining x-bearing zero-tight slice cannot fund it

Every \(L_{00}\) source has inactive trace \(J\subseteq I\), witness tag \(w\subseteq\{u,v\}\), and an edge-free active mask \(A\). Joining it to the nine prepaid tagged packets gives the three distinct active shadows \(e\cup A,f\cup A,T\) at the same inactive trace \(J\), with all nonempty tags obtainable by adjoining a packet tag to \(w\). In particular these preserve \(00\); a shadow in this tight trace cannot be a shell row, since omitting two tight marks already omits two projected coordinates. It also cannot be one of the four witness-free prepaid lifts.

* **Nonempty inactive trace \(J\).** All tagged shadows are unpaid, since the nine prepaid \(00\) packets had empty inactive trace. An untagged source would force three masks in each of three tags, nine unpaid rows, impossible with \(B\le6\). For a fixed nonempty tag \(w\), keep just the shadows in the **same tag** \(w\), which occur by adjoining the packet of tag \(w\). Let the source masks have \(a\) different left slot states and \(b\) different right slot states. There are at most \(ab\) sources and at least \(1+a+b\) distinct shadows in the same physical bank and tag. Indeed the two proper shadow lists lie on different full matching edges, each retaining the unchanged opposite slot. The global edge-free cap allows only empty or its fixed chosen endpoint in each slot, so \(a,b\le2\) and \(ab\le1+a+b\). Hence the distinct unpaid same-tag shadows pay for every source in this bank. These charges are disjoint across tags and inactive traces.
* **Empty inactive trace.** Apart from the empty set, a row must have rank at least four. With at most two active coordinates, no tight marks and at most two witnesses, the only possible nonempty \(L_{00}\) row has both witnesses and both chosen active endpoints. It is unique if it exists. It forces the two proper size-three active shadows \(e\cup A,f\cup A\) tagged \(uv\); neither mask is \(e,f,T\), so both are unpaid, and they cannot collide with the preceding nonempty banks.

Thus every \(L_{00}\) source except the possible empty row is covered by the at most \(B\) distinct unpaid rows. In fact the empty-trace nonempty source costs two, but we only need
\[
                     |L_{00}|\le 1+B=22-n.                    \tag{2}
\]
Together (1) and (2) imply \(3n\le44\), contrary to \(n\ge15\). This proves the claim for any witness-tagged row omitting \(z\); symmetry handles omission of \(y\). The remaining matching profiles must be tested with all witness-bearing \(L\) rows in tight trace \(11\).

## Exact local replay and archival inputs

For a fixed nonempty inactive trace, enumerate the 16 possible local sources from active masks \(0,1,4,5\) (two fixed independent endpoints in matching slots \(3,12\)) and four witness tags. For all \(2^{16}=65,536\) source families form the exact shadow set, duplicating tags only when forced by union. All 32 families whose union of shadows costs at most six have no untagged source and obey the one-row-per-paid-shadow bound. (Including the empty family gives one equality.) At empty inactive trace, the four choices of a two-endpoint cap give precisely one possible nonempty source apiece, and each has two proper unpaid masks. The proof uses neither floating-point optimization nor assumptions about closure among unpaid rows.

- [March two tilings and a common square](https://github.com/eliottcassidy2000/math/commit/e8204afe6d7d1f2864cecf83e448db1db3cfbbd9) keeps two different local halves in one named ambient chart. Here the same \(80\)-row table supports both degree charges and the leftover zero-tight shadow budget.
- [July divisor parity and carry facets](https://github.com/eliottcassidy2000/math/commit/66c1e475fdfa188e9cd6c548c49335df1046b075) retains the labelled local divisor data instead of only the scalar discriminant. Here the raw same-tag match retains separate left and right slot labels.
- [October cusp-shell certificates](https://github.com/eliottcassidy2000/math/commit/fc8da89dd0f8eb5032809947a193cb242cf9af92) distinguish low-shell certificates from additional deeper cases. Here the empty inactive bank is prepaid only for its nine named masks; the new size-three masks are not absorbed by that credit.
