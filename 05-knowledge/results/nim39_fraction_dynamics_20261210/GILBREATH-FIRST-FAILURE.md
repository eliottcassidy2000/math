# One marker can protect millions of Gilbreath endpoints

**PROVED reduction.** Once a suitable row is bounded by three, the question about a whole band of wall depths reduces to comparing two nondecreasing integer sequences. One comes from zero runs in the predicted binary wall. The other records the positions of values 1 and 2 in that row. A single such position can settle a whole band even when threes survive forever. The comparison also gives a necessary condition for safety on arbitrary rows, without any height bound.

**FINITE-EXACT.** In the first $2^{24}$ half-gaps between consecutive odd primes from 3 through 310,248,343, the predicted wall has no zero run longer than 24. Row 229 still has **four threes**. It is bounded by three, and the one entry $A(229,24)=1$ protects every depth from 253 through 16,777,215. The initial 253 wall values are checked directly. This is a compression of the certificate. The [older dyadic cap-two test](GILBREATH-DYADIC-WALL.md) and calculations at much larger prime cutoffs provide separate context.

The inputs needed at infinite depth remain **OPEN**. In particular the finite zero-run bound 24 is not an assumption about later primes.

## Forecast the interval before reading the heights

Write $A(0,i)=g_i=(p_{i+1}-p_i)/2$ with $p_0=3$, and $A(t+1,i)=|A(t,i+1)-A(t,i)|$. Let $W_t=A(t,0)$. As in the [wall reduction](GILBREATH-WALL-RESCUE.md), Gilbreath is equivalent to $W_t\in\{0,1\}$ for all $t$. The following argument works for any nonnegative integer input with $g_0=1$.

Compute the forecast
$$
 b_n=W_n\bmod 2=\bigoplus_{j\subseteq n}(g_j\bmod2),
$$
where $j\subseteq n$ means every one bit of $j$ is a one bit of $n$. This is the binary Pascal rule by taking the coefficient mask of $(1+z)^n$ in characteristic two. For $n\ge1$ put
$$
 s_n=\max\{i<n:b_i=1\},\quad u_n=n-s_n,\quad
 \lambda_n=\begin{cases}u_n& b_n=0,\\0&b_n=1.\end{cases}
$$
Thus $\lambda_n$ is the length of the trailing zero run at $n$.

Suppose the wall is safe strictly before $n$, and write $s=s_n,u=u_n$. The [last-one identity](../../../research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) gives
$$
 (A(s,0),\ldots,A(s,u))=(1,\ldots,1,X),\qquad W_n=|1-X|. \tag{1}
$$
Indeed $W_s=1$ and each successive zero forces one more equal entry. This uses no assumption on the new endpoint. For any $0\le d\le s$, the **entire** row-$d$ input determining $X$ is
$$
 I_n(d)=[u,n-d],\qquad X=(D^{s-d} A(d,\cdot))_u,
$$
with $D$ adjacent absolute difference. There is no unknown source or path in this address.

## A necessary test becomes exact at three

Define the rightmost marker
$$
 r_d(n)=\max\big(\{0\}\cup\{i\le n-d:3\nmid A(d,i)\}\big).
$$
An absent marker has value zero. Only positive indices are needed. Under a cap of three the marks are precisely heights 1 and 2.

**PROVED.** With the preceding wall safe, $\lambda_n>r_d(n)$ forces a failure. If the maximum on $I_n(d)$ is at most three then
$$
 \boxed{\quad W_n>1 \quad\Longleftrightarrow\quad \lambda_n>r_d(n).\quad} \tag{2}
$$
In this bounded case the failure has $W_n=2$, $r_d(n)=u-1$, and the entire terminal interval $I_n(d)$ consists of zeroes and threes.

For the first implication $b_n=0$ and all inputs of $X$ are divisible by three. Equation (1) makes $X$ odd, so $X\ge3$. For the converse under the cap, failure requires $X=3$, which makes $b_n=0$. A maximum survives only if the entire input consists of multiples of that maximum. Indeed its larger-parent path must pay zero at every step, and the [route gcd identity](GILBREATH-ROUTE-GCD.md) gives gcd three. Equivalently, start with the apex and reconstruct each previous row from its differences and a zero sibling. Thus the interval has no mark. Immediately to its left $A(d,u-1)$ cannot be divisible by three, since then $A(s,u-1)$ would be divisible by three, contradicting (1). This pins the last mark exactly. The argument includes $d=s$.

The residual obligation is precise even when the cap is unknown. If the marker test passes but a first failure occurs, **every** row $d\le s$ on which it passes must have a height at least four in that particular interval. For $b_n=0$ even more is necessary for safety. The interval must have gcd one since $X=1$. Each modulus $m\ge2$ can replace three in the necessary test. A purported missing mark modulo $m$ certifies a contradiction to safety without computing any later rows.

## Turn the endpoint tests into a small set of certificates

On a band $N\le n<2N$ choose one $d\le s_N$. Assume safety before $N$. Let
$$
 L_N(n)=\max_{N\le j\le n}\lambda_j.
$$
If the cap holds on all indicated intervals, safety through $2N-1$ is equivalent to $L_N(n)\le r_d(n)$ throughout the band. This follows by induction from (2) since $r_d$ is nondecreasing. It suffices to check only the times when $L_N$ sets a new positive record. Those times lie in $O(\sqrt N)$ different zero runs on **every** tape. Except for the run already open at $N$, a new run exceeding the preceding record $j$ must spend at least $j+1$ positions before contributing. A single run can still set many records.

For the forecasts $b_n=0$, choose the first interval $I_n(d)$ not yet hit in increasing $n$, mark its rightmost available point with $3\nmid A(d,i)$, and continue. Reject if none exists. This greedy procedure uses the fewest available marks because replacing any point for the current interval by its rightmost available point cannot lose a later hit. The chosen points $j_1<j_2<\cdots$ have
$$
 j_{i+2}>j_i+(s_N-d+1)-1 .
$$
Indeed the interval selecting $j_{i+1}$ starts after $j_i$ and has at least $s_N-d+1$ sites. The next selected point is beyond its right end by maximality of the previous choice. Thus at most $2+4N/(s_N-d+1)$ marks suffice whenever all tests pass. With one common mark it suffices that
$$
 \max_{N\le n<2N}\lambda_n\le j\le N-d,\qquad 3\nmid A(d,j). \tag{3}
$$
The identical argument works on any longer band with the same lower endpoint and upper limit on $\lambda_n$.

**PROVED on the prime tape using the inherited period estimates.** If $d\le s_N/2$, the upper bound on the number of required marks is $N^{o(1)}$. Indeed the first $N$ gap bits are an XOR of the Pascal masks with indices at most $s_N$ by binomial inversion. They have period the least power of two strictly greater than $s_N$, restricted to that prefix. The [unconditional mismatch bound](GILBREATH-LOG-MISMATCH.md) excludes any such period $\le N^{1-\epsilon}$ for every fixed $\epsilon>0$ at sufficiently large $N$. Consequently $s_N=N^{1-o(1)}$. **CONDITIONAL** on an attained rightmost mod-four zero, the [linear period exclusion](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) gives $s_N\gg N$, hence $O(1)$ marks. These are size guarantees for feasible certificates. They do not produce the cap or the marks.

**Strict gain in the allowed heights.** The positive tape $1,2,3,5,8,8,\ldots$ starts row one with $(1,1,2,3)$ followed by zeroes. The four successive prefixes are
$$
 (1,1,2,3),\quad(0,1,1,3),\quad(1,0,2,3),\quad(1,2,1,3),
$$
then the first repeats. Column three remains at height three forever. The longest zero run is one and column two always supplies a marker. This demonstrates why neither a global cap of two nor a positive-slope exclusion of all orange is necessary for the endpoint certificate.

## A local cap-four test without the next rows

**PROVED.** Choose a dyadic $T\ge1$ and sample row $a$, intending to use $d=a+T$. For each needed column $i$ let $V_i$ be the length-$T+1$ window beginning there on the sample row. Suppose each window has diameter at most four. Their heights need not share a common bound. Then the row-$d$ cell equals four exactly when

* the diameter is four,
* only the two extremes occur,
* the endpoints of $V_i$ differ.

To see this, the first difference has cap at most the diameter. Survival of a four forces all first differences to be 0 or 4 by the maximum principle, forcing the two-extreme alphabet. Conversely on that alphabet the evolution after scaling is XOR, and $(1+z)^T=1+z^T$ leaves just the two endpoints. For a mark at $i$, it suffices that its endpoints have opposite parity and that its diameter is at most two, or three with an interior value present. In both cases the output is odd and at most two, so equals one. Thus a window-by-window bound and a few local witnesses on one earlier row suffice.

At a global cap of four one can instead take $T$ at least the longest run in $\{0,4\}$ containing a four. Then no four can survive. This is the [maximum-cut mechanism](GILBREATH-MAXIMUM-CUTS.md) stopped one level earlier. In its conditional budget one can consequently require the weighted strip bound only for $h\ge4$, and replace the height-three strip bound by the marker tests on the first row with cap three. For example its bound $h^{1/5}L_h\le (2N)^{17/30+o(1)}$ for $h\ge4$ before $(2N)^{99/100}$ forces such a row by $(2N)^{74/75+o(1)}$, eventually before $s_N/2$. Apply the previous band test to that row. A proof at infinite depth still requires both inputs and the finite initial range.

## Prime certificate and checks

Use the first $2^{24}$ odd-prime half-gaps. The previous black before $253$ is at $250$. Compute the wall directly through depth 252. The binary subset transform of the entire input gives a maximum zero-run length **24**, attained just after depth **1,451,838**. For clarity the two integer row histograms are

| depth | 0 | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
|228|8,388,926|8,388,058|2|1|1|
|229|8,389,346|8,387,633|4|4|0|

Row 228 has just one four, at index 10,655,280, with both neighbors positive. Its entries at 24 and 25 are 0 and 1. The local test with $T=1$ gives the cap and the mark at row 229. For every remaining depth, $s_n\ge250$, $n-229\ge24$ and $\lambda_n\le24$. Equation (3) with $j=24$ proves the claim by induction.

Run `python3 -B gilbreath_first_failure.py` in this directory with NumPy. The [checker](gilbreath_first_failure.py) additionally enumerates 97,655 tapes starting at 1 with one to seven further entries in $\{0,\ldots,4\}$, including 162,972 cap-three interval tests and 1,183 alarms, and 5,446 windows of diameter at most four for $T=1,2,4$ over $\{0,\ldots,5\}$. No asymptotic runtime claim for obtaining an arbitrary deep integer row follows.
