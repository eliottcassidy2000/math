# When a Pascal discrepancy really kills the same three

**PROVED.** A long unpaid run of an odd winner clears larger neighbors from a growing interval on the opposite side. At an entrance to the final three, divisibility then leaves just zeroes and threes there. We get an **exact integer loss test** on the next run, even when the row at the start had unbounded entries. This differs from replacing the cut by a [bounded model](GILBREATH-TERNARY-STRIP.md). The cells tested below are the original ones.

## Larger neighbors have limited time

Take any nonnegative integer difference triangle. Start with a specified cell of **odd** value $h$ in column $x$ on some row. Follow it for $L$ unpaid steps. Right expansion keeps the column, left expansion decreases it by one. Suppose $E$ of those steps expand left. Reflect the whole statement if desired. Fix $T\ge1$ with $T+E$ sites available to the left in the starting row. Let $M$ be the maximum of those sites and $h$. Let $P$ be the least power of two at least $T+E$.

If $M\le h$ the $T$ sites immediately to the left at the end are all at most $h$. For $M>h$ the same conclusion holds if
$$
                   L\ge P(M-h-1+T+2E).                         \tag{1}
$$
The condition needs no assumption on other payments or heights outside the indicated starting sites and path. At $T=1$, $E=0$ it is sharp. With $h=1$ and immediate neighbor $M\ge2$ that neighbor decreases by one per step until it reaches one.

**Proof.** Suppose a final site in the indicated interval is larger than $h$. Its own larger-parent path stays above $h$ throughout, strictly to the left of the chosen winner. The paths cannot cross without meeting. Consequently the larger path starts among the specified sites and pays at most $M-h-1$ in total. Its distance to the chosen winner never exceeds $T+E$ since it can decrease only on left expansions of the latter.

On right expansions of the chosen winner the larger path either stays in its column or moves left. The latter increases distance by one, so there are at most $T-1+E$ such moves. Mark them and the $E$ left expansions of the chosen winner. At most $T-1+2E$ steps are marked.

During any remaining consecutive stretch both columns stay fixed, say at distance $i$. Index sites to the left of the chosen winner by distance $j$ and take parities $y_j$. Then $y_0=1$ and $y_j(t+1)=y_j(t)+y_{j-1}(t)$ over the binary field. The sibling **actually paid by the larger path** has parity
$$
               y_{i-1}(t)=\sum_{a=0}^{i-1}\binom ta y_{i-1-a}(0).
$$
It has period dividing $P$ and is nonzero in every $P$ successive dates within the stretch. The top coefficient is one and the first $i$ Pascal rows are invertible. Thus a stretch of length $b$ with payment sum $m$ has $b\le Pm+P-1$. With $c$ marked steps, summation gives
$$
  L\le c+P(M-h-1)+(c+1)(P-1)\le P(M-h-1+T+2E)-1.
$$
This contradicts (1). Parity alone sufficed because only actual skipped parents on this single larger path were counted. Even $h$ can be treated after division by a common power of two if the whole relevant region allows it.

## The next turn, with no ceiling on the starting row

Take $E=0$. Use $r$ for the starting depth and $A$ for the integer triangle. Necessarily
$$
            A(r,x)=h,\qquad A(r,x+1),\ldots,A(r,x+L)=0 .
$$
The first nonzero site would propagate unchanged through the earlier zeros and be a positive sibling. Suppose the $T$ sites on the other side are multiples of $h$. Set $b_i=A(r,x-i)/h$ for $0\le i\le T$, so $b_0=1$. Use (1), or the automatic case $M\le h$. Then for **every** $1\le t\le T$ the same $h$ can take $t$ consecutive left extensions without paying if and only if
$$
         b_i\bmod2=[i\mathbin{\&}(L-1)=0]\qquad(1\le i\le t).      \tag{2}
$$
At the **first** failed index, if the prescribed extension is attempted, the skipped value is exactly $h$. The comparison ties and gives zero. A payment of one cannot rescue this continuation.

Indeed the opposite entries at time $r+L$ are multiples of $h$ and at most $h$, so their normalized parities are their actual normalized values. With distance zero included their generating polynomial modulo $z^{T+1}$ is
$$
                 (1+z)^L \sum_{i=0}^T b_i z^i .
$$
Its first $t$ nonconstant coefficients must vanish, by the same propagation through zeros. Invert $(1+z)^L$ and apply Lucas to $\binom{L+i-1}i$. Triangularity gives the first failed coefficient exactly. Without the time or cap condition, a parity pass can hide an even multiple. For example $h=1,L=T=1,b_1=3$ passes the low bit but the incoming sibling is two.

Formula (2) uses the odd-height assumption for the unscaled cap argument. If divisibility is given one may instead apply (1) with boundary one and normalized maximum $M/h$.

## What only three windows would force on primes

**PROVED with the analytic inputs below.** Suppose a sequence of late first failures of height two from six has all its turns on $[D,s]$ covered by three ordinary intervals of $D$ dates, with $D$ the least power of two at least $n^\alpha$, $17/30<\alpha<1$. Here $s$ is the last earlier wall one. Let $j$ be the first of those turns and $L=j-D$. Necessarily
$$
       L=n^{1-o(1)},\qquad L\ll_b s/(\log s)^{b-1}
          \quad(1<b<1/d(\rho)).                                 \tag{3}
$$
Here $\rho$ is the mod-four spectral edge and $d$ is the [zero-density exponent](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line). Such a sequence requires an unattained edge, so $\rho>1/2$ and this interval of $b$ is nonempty.

Indeed the [phase-box theorem](GILBREATH-PHASE-BOXES.md) applied with arbitrarily large fixed exponents below one forces three separated dates of those larger scales. Each occupies a different one of the three small intervals. Thus even the earliest interval begins at $n^{1-o(1)}$. At an attained edge boundedly many boxes cannot suffice. The height throughout is three. Up to reflection, row $D$ therefore has $3,0^L$ beside the chosen position $x$.

Write $g_i=(p_{i+1}-p_i)/2$ from $p_0=3$ and $a_i=g_i\bmod2$. These $L$ zeros force $a_i=a_{i+D}$ on $L$ consecutive starts by the dyadic identity. Trim one end if needed to use just $a_0,\ldots,a_{n-1}$. This word has period the least power of two at least $s+1$, by Pascal inversion of the wall bits vanishing after $s$ through $n-1$. Translate the start of the periodic piece down by a multiple of this period into $[0,2s+2)$. All required parities are unchanged. Its midpoint rank $R$ is between $L/3$ and $O(s)$. Around its prime $X$ the interval $[Xe^{-w},Xe^w]$, $w=(\log X)^{1-b}$, reaches only $O(Rw)$ ranks away by the short-interval prime input used in [translated stages](GILBREATH-TRANSLATED-STAGE.md). If $L$ exceeded a sufficiently large multiple of $s/(\log s)^{b-1}$, all those ranks would lie inside the periodic piece. The cited local mismatch bound forbids this because $D\le X^{1-\delta}/2$ for some fixed $\delta>0$. This proves (3).

Finally let $0<\eta<19/40$. On the side opposite that straight run take up to $T=\lfloor n^\eta\rfloor$ sites, truncating at the boundary of the row-$D$ support of $A(s,n-s)$. They are divisible by three by the [route gcd](GILBREATH-ROUTE-GCD.md). The [prime maximum estimate](GILBREATH-MAXIMUM-CUTS.md) gives $M\le n^{21/40+o(1)}$. Thus $P(M+T)=o(L)$, and the very next straight run must satisfy (2) through its length or $T$, whichever is smaller. In the orientation with the first run expanding right, this reads
$$
              a_{x-i}\oplus a_{x-i+D}=[i\mathbin{\&}(L-1)=0].
$$
The other orientation tests $x+i$. Each first mismatch would kill the same three if it continued in that direction.

**OPEN.** The next run might end before the mismatch. The logarithmic upper bound in (3) is consistent with its lower bound. Even a fourth separated turn would still have to be converted into a paid comparison. This identifies where to test consecutive primes without inferring a loss from a different branch.

**FINITE-EXACT.** Run `python3 -B gilbreath_straight_wing.py` here. The [checker](gilbreath_straight_wing.py) enumerates normalized left words of widths 1 through 6 on $0,\ldots,4$ at three times beginning at the bound or time one, whichever is later. All 58,590 tests agree, with 56,985 first ties and 1,605 complete passes. It also takes every $T=1,2,3$, $E=0,1,2$, $h=1,3$ and every left word of width $T+E$ over the same alphabet with maximum above $h$. Of 7,748 inputs, 4,992 allow at least one placement of a positive number of the prescribed detours, including 426 at height three. All reachable final states meet the cap.
