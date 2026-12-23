# Recovering two contact rows from a single Hamilton count

**PROVED, using the finite terminal certificate.** At each width $n\ge1$ there is one fixed suffix that makes the lower Hamilton count injective on all $4^n$ two-apex contact words. It uses only two nonzero letters. A second construction uses two readings whose suffixes have lengths two and three. Neither construction changes an earlier contact or reverses the apex arc. Both have exact sevenfold companions.

Use the [corrected three-coordinate splice](chan-pak-spliced-independent-apices.md) and the notation of [the terminal ladder](chan-pak-two-apex-23-61.md). The two apices satisfy $a\to b$. On the transitive spine write $w_i=2u_i+v_i$ with $u_i,v_i$ recording wins by $a,b$. Read the two rows as binary integers $U,V$ with the first position most significant. The observations below are ordinary Hamilton path counts
$$
L_t(w)=Xc_1(w)+Yc_2(w)+Zc_3(w),\qquad (X,Y,Z)=(A_1^t,A_2^t,A_3^t).
$$
Here $t$ is the number of terminal blocks, and replacing one block multiplies the reading by seven. This applies to every probe word used below.

## Separating the coordinates

For maximum probe width $m$ use $t=\lceil(m+2)/65\rceil$. Each individual contribution to $c_1,c_2$ has absolute value at most two by the run formula. For $c_1$, separate the cases of an empty middle gap, a nonempty middle gap with empty tail, and both nonempty. For $c_2$ the negative term is bounded by two and the positive indicators sum to at most two. There are two orders and at most $3^m$ assignments per order. Thus $|c_1|,|c_2|\le4\cdot3^m$. The terminal certificate gives
$$
Z>3^{65t}Y>8\cdot3^m(X+Y),\qquad Y>3^{86t}X>8\cdot3^m X.
$$
The nearest integer to $L_t/Z$ is $c_3$. Subtract $Zc_3$ and divide by $Y$ to read $c_2$ by nearest integer, then recover $c_1$ exactly.

One block also suffices at every width if additional spine sites are allowed. Appending $r$ zero letters multiplies the three coefficients by $1,2^r,3^r$, respectively. Such a site beats both apices and the terminal, so it is equivalent to a singleton joined in front of the terminal. Take $r=3(m+3)$ and replace $X,Y,Z$ by $A_1,2^r A_2,3^r A_3$. Both separation inequalities with $8\cdot3^m$ still hold because $(3/2)^3>3$. Here $m$ counts the probe before the final padding.

## One reading by separating two ternary residues

Write $c=c_3$. The corrected splice gives
$$
c(w)=\sum_{i<j}2^{j-i}3^{n-j}(u_i v_j+v_i u_j).
$$
For suffix $s$ of length $L$ with local bits $u'_j,v'_j$, split this sum into prefix, suffix and crossing pairs to get
$$
c(ws)=3^L c(w)+c(s)+\sum_{j=1}^L 2^j 3^{L-j}(u'_j V+v'_j U).
$$
Suffix pairs retain both differences of indices, so their contribution is exactly $c(s)$.

Set $k=\lceil n\log_3 2\rceil$ and append the word
$$
s=0^{k-1}\,2\,0^{k-1}\,1.
$$
Then $c(s)=2^k$, and the single reading of $ws$ gives
$$
D=c(ws)-2^k=3^{2k}c(w)+2^k3^k V+2^{2k} U.
$$
First recover $U$ as the least nonnegative residue of $2^{-2k}D$ modulo $3^k$. Next recover $V$ as the least nonnegative residue of $2^{-k}(D-2^{2k}U)/3^k$ modulo $3^k$. Division by $3^k$ is exact before taking the second residue. Both inverses exist and $0\le U,V<2^n\le 3^k$. Restoring leading zeros recovers every contact, hence also the Nim sums, weights, and the two rows' Zeckendorf legality. Legality itself is preserved by this probe if $k\ge2$. For $n=1$ one can increase $k$ to two to keep the separating zero.

At widths $23,61$ this uses $k=15,39$ respectively, giving probe widths $53,139$ and $t=1,3$. For fixed $n$ there are exactly $4^n$ distinct lower counts in this family. The suffix length is within one site of optimal among decoders using only $c(ws)\bmod 3^L$ for one fixed suffix of length $L$, because they require $3^L\ge4^n$. This bound does not address decoders using the other coordinates or the full quotient.

## Two short readings by cancellation

Let $(a,b,c)$ and $(d,f,g)$ be the coefficients recovered from $w12$ and $w112$, where each displayed digit is a letter. Then
$$
\begin{aligned}
108U&=12(a-d)+6(b-f)-19c+5g-28,\\
18V&=6(a-d)+3(b-f)+4c-2g-14.
\end{aligned}
$$
The probe $112$ places consecutive ones in the second row, so these two short readings use unrestricted suffixes.

For a proof, fix the apex order and assign the prefix sites to gaps $0,1,2$ before, between and after the apices. Retain the last bit of gap 0, the empty marker or the first and last bits of gap 1, and the empty marker or the first bit of gap 2, with bits read relative to the current apex order as in the splice. This gives $2\cdot5\cdot3=30$ states per order. For each state sum the two suffix outputs over their $3^2$ and $3^3$ assignments. The following table gives the two linear forms before the constant subtractions. A plus means the first bit is one and an empty symbol means the entire gap is empty.

| Gap 1 | Gap 2 | Order $a,b$ | Order $b,a$ |
|---|---|---:|---:|
| $\varnothing$ | $\varnothing$ | $(-4,-2)$ | $(32,16)$ |
| $\varnothing$ | $+$ | $(-18,0)$ | $(42,-6)$ |
| $+$ | $\varnothing$ | $(66,6)$ | $(18,18)$ |
| all other | cases | $(0,0)$ | $(0,0)$ |

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_two_read.py) verifies the table on all 60 states directly from the corrected transfer. For the first three rows of the table the forward prefix masses are $1,V,U$ and the reverse masses are $1,U,V$. Indeed, when one of the two gaps is active, its first site $j$ forces every earlier site into gap 0, and each later site has two choices. The mass is therefore the corresponding binary row with weights $2^{n-j}$. Multiplying the table by these masses gives $(108U+28,18V+14)$, proving the formulas for every width.

Run `python3 -B 04-computation/experiments/chan_pak_two_read.py` for the state proof, both decoders on all 5,460 nonempty words through width six, and the two width-$23,61$ examples. The suffixes change the counts. No primality is asserted for the probe counts.

**OPEN.** A proposed single reading in the one-suffix family has an exact membership test. Decode the two integers, reject out-of-range results and recompute the reading. The suffix allocates enough ternary places to distinguish every input, but fixes those places in advance. It gives no way to ensure a prescribed prime belongs to the image. In particular the sparsity bound for the rounding regime in [the terminal ladder](chan-pak-two-apex-23-61.md) still applies.

## Two more prime pairs before probing

These are additional examples, distinct from those in the corrected ladder note. At $t=1$ the **unextended** words below have prime bare counts and prime lower counts $p\equiv1\bmod7$. Their exact companions give $7p$. Both rows are legal with Nim sum equal to the width. The [checker](../04-computation/experiments/chan_pak_two_read.py) uses PARI/GP to generate and validate both primality certificates per example and prints the full counts.

| Word | Row weights | Bare prime | Digits of $p$ |
|---|---:|---:|---:|
| `30020020030021010201010` | 6, 6 | 8839016377 | 170 |
| `2102100210102103030202012001000002010002102000003010020030301` | 16, 16 | 16934809195390254500323751197 | 188 |

The [separate edge-level DP](../04-computation/experiments/chan_pak_splice_direct_dp.py) checks the underlying splice on the bare hosts and four terminals over every word through width five, 6,825 comparisons. It does not enumerate the large examples.
