# The exact prime sums and a uniform prime-power obstruction for same-shape Pollock pairs

December 10, 2026. Builds on [Euler's balanced-divisor reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796934981108199). Indices are allowed to be zero. These are global obstructions for two summands, compatible with the all-moduli theorem.

The exact positive prime outputs in the following pairs are
\[
\begin{array}{c|c}
T+T & 2,5,11\\
T+D & 2,5,11\\
D+D & 2\\
O+O & 2,7,19.
\end{array}
\]
The extra tetrahedral prime is \(11=T(1)+T(3)=1+10\), which also equals \(D(1)+T(3)\). In the last row 19 uses a zero index; the positive-index prime outputs are 2 and 7. For \(I+I\), no positive target N with \(27N-8\) prime is represented except N=1.

For T and D write the input coordinate of T(a) as x=a+1 and that of D(a) as x=3a−1; in both cases the value is \((x^3-x)/6\). For the two chosen inputs put \(s=x+y\). Then \(6N=s(s^2-3xy-1)\). If \(s\ge7\), the inequality \(xy\le s^2/4\) implies \(N>s\). Hence when N=p is prime, \(s>6\) cannot divide \(6p\). The finite check \(s\le6\) gives precisely the first three rows: for T+T this is \(a+b\le4\); for T+D the D-index can be only 0,1,2; for D+D it is \(a+b\le2\). The small values with s nonpositive are harmless. For O+O use \(3N=s[2(s^2-3xy)+1]\) at unshifted indices; \(s\ge4\) again forces \(N>s\), and checking \(s\le3\) gives the table.

For I+I take \(x=3a-1\), \(y=3b-1\), so \(54N-16=s[5(s^2-3xy)+3]\). If \(P=27N-8\) is prime, the right hand side equals \(2P\). At any positive N, \(s=3(a+b)-2\) is at least one. If \(s\ge4\) then \(P>s\) and \(s\nmid 2P\), impossible. Thus \(a+b=1\), giving N=1. In particular the omitted targets include all but one from the shifted prime progression \(27N-8\).

## Uniform in the exponent

There is an absolute \(p_0\) such that for every p>p_0 and every exponent \(e\ge1\) not divisible by 3, none of the first four pairs represents \(p^e\). Nor does \(I+I\) represent any integral \(N\) with \(27N-8=p^e\) under the same conditions.

In all five factorizations the recorded prime power \(P\) satisfies \(dP=sB\) for \(d\in\{2,3,6\}\). At positive heights beyond a fixed threshold, \(s>0\) and \(B\asymp s^2\) with absolute constants. The lower bound follows from \(xy\le s^2/4\); for the upper bound, the depressed inputs have \(x,y\ge-1\), so \(xy\ge-(s+1)\). Hence \(s\asymp P^{1/3}\). If \(P=p^e\), the divisor condition says \(s=d' p^j\) with \(d'\mid d\), and it follows that \(p^{j-e/3}\) stays between two fixed positive constants. For p sufficiently large this is possible only with \(j=e/3\). The argument does not depend on e; it is a balanced-divisor condition, not a search for a residue obstruction.
