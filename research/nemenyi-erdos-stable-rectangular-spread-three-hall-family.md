# A stable rectangular spread-three family with a genuine Hall obstruction

The 4×14 example in the [compressed spread test](nemenyi-erdos-rectangular-page-spread-constant-type-test.md) generalizes to an infinite family where a width-two interval passes every separate margin check but still fails a common cut. It is distinct from the [3b−2 family](euler-erdos-infinite-rectangular-spread-three-family.md), where both candidate intervals fail at the separate margins.

Let \(b\ge4\), \(q\ge1\), \((b-3)q>4\), and set
\[
 c=(b-1)q-1,\qquad a_0=bq+1.
\]
For every nonnegative \(a\equiv \pm a_0\pmod{bc}\), the optimum spread in the two-sided omission host is exactly three. For example \(b=4,q=5\) gives \(c=14,a_0=21\), and the two sharp residues are 21 and 35 modulo 56.

## Base lower bound, even for signed omissions

Set \(a=a_0\), allowing the entries of the omission board to be signed integers for the lower bound. The mean page count is
\[
 \mu=\frac{(b-1)(c-1)a_0}{bc}
      =c+1-\frac1b-\frac{2-1/b}{c},
\]
strictly between \(c\) and \(c+1\). Thus the only candidate width-two ranges are \([c-1,c+1]\) and \([c,c+2]\).

For \([c,c+2]\), every row quota \(u_i\) is at most \(a_0-\lceil c^2/(c-1)\rceil=q\) by its page row total \((c-1)(a_0-u_i)\). Their total cannot reach \(bq+1\).

For \([c-1,c+1]\), the row totals instead give every row quota at least
\[
 a_0-\left\lfloor c(c+1)/(c-1)\right\rfloor=q.
\]
Consequently there is a single high row of quota \(q+1\), and all other row quotas are \(q\). The column totals give \(v_j\ge1\), because \(b(c+1)=(b-1)(a_0-1)\). At least \(2c-a_0=(b-2)q-3>q+1\) columns must have quota exactly one. In every quota-one column, the page upper bound limits its entries in all low rows to zero from above:
\[
 N_{ij}\le(c+1)-a_0+q+1=0.
\]
The high row must then contribute at least one in each such column, even if the other entries can be negative. In any column of quota at least two, the lower page bound forces its high-row entry to be nonnegative, since \(N_{ij}\ge(c-1)-a_0+(q+1)+v_j=v_j-2\). The high row therefore spends more than its available quota. This is the joint obstruction.

Both shores can nevertheless pass their separate checks for \([c-1,c+1]\). Take the row quotas above and choose the column quotas to be one or two, with \(a_0-c\) twos. The two kinds of row page totals and the two kinds of column totals all fit their respective bands. The obstruction only appears when assigning the low columns to their allowed rows.

## Stability under layers and complementation

If \(a=a_0+tbc\), subtract \(t\) from every omission entry; the remainder is a signed board of total \(a_0\), and every page shifts by the same constant \(t(b-1)(c-1)\). If \(a=-a_0+tbc\), instead replace each omission entry by \(t-N_{ij}\); the resulting signed board has total \(a_0\), and every page is reflected about the same constant in the affine relation \(P'_{ij}=t(b-1)(c-1)-P_{ij}\). Both preserve spreads, so the signed lower bound applies to both residue classes at all heights. The universal upper bound of three comes from rounding an omission board with each of the row, column, and cell spreads at most one, as in the compressed spread test.

This is an exact obstruction inside the stipulated shared host. It does not resolve either unrestricted Erdős problem.
