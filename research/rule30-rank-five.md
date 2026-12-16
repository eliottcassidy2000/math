# Four and five consecutive collision observations

**PROVED by FINITE-EXACT cones.** The [moving collision bit](rule30-rank-neighbor.md)
\(f_t=N_t(1)\oplus N_{t+1}(2)\), \(N_t(i)=x_t(i)x_t(i+1)\),
sometimes forces a center bit without any observed center history.
With \(r=x(1)\), the two conclusions for every integer-line
trajectory are
\[
 \begin{aligned}
 f_{t..t+3}=1111 &\Longrightarrow (c_{t+2},r_{t+2})=(0,1),\\
 f_{t..t+4}=11111 &\Longrightarrow
 ((c_{t+j},r_{t+j}))_{0\le j<4}=((1,1),(1,0),(0,1),(0,1)).
 \end{aligned}
\]
In particular the first test forces \(m_{t+2}=1\). Two overlapping
five-runs starting one date apart contradict the second implication,
so **no run of six ones** occurs in \(f\).

The path constraint behind the test is that
\(N_t(i)=x_t(i+1)(1-x_{t+1}(i+1))\). The two terms defining \(f\)
are therefore descent indicators on neighboring traces at shifted
dates. Each has no adjacent ones. The terms are also disjoint,
since \(N_t(1)=1\) forces \(x_{t+1}(2)=0\). Thus they alternate
on a run of ones in \(f\).

For the stronger conclusions, translate time to zero and take all
\(2^{2n+3}\) assignments of sites \(1-n,\ldots,n+3\). This contains
the support of every \(c_i,r_i,f_i\) for \(0\le i<n\). Shrink the
row at both ends each step, keeping a history only if its next
collision bit is one. The [checker](../04-computation/experiments/eight_rule30_five.py)
gives 24 surviving assignments at \(n=4\), 16 at \(n=5\) and none
at \(n=6\). Encoding \(2c_i+r_i\), their distinct histories are
\(0111,0113,2111,2113,3211,3213\) at four and \(32111,32113\)
at five. Thus length five is attained on the line. No occurrence
assumption about the single seed is needed.

    python3 04-computation/experiments/eight_rule30_five.py
    python3 -O 04-computation/experiments/eight_rule30_five.py

This gives a rank test using only \(f\). In each sampled row force a
center entry at index \(j\) to one when five ones start at \(j\), and
to zero when four ones start at \(j-2\), restricting each test to
available dates. Any binary completion of the resulting partial
matrix has rank at least its minimum completion rank. In particular
a submatrix with forced diagonal ones and forced zeros below the
diagonal bounds the actual center rank from below by its order,
regardless of the unobserved entries.
