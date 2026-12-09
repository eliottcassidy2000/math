# Forward divided transport restores the ordinary golden matrix

The finite polygon model has a ramified conductor digit. There is also an independent *forward* recovery theorem on the ordinary Z_5 branch containing the Fibonacci square.

For any prime p≥5 and sign e=±1, D_p maps 2e+p^a Z_p bijectively to 2e+p^(a+2) Z_p, for a≥1, and
\[
 v_p(D_p(x)-D_p(y))=v_p(x-y)+2
\]
within either fixed signed chart. To see it at +2, generating the second-kind recurrence gives
\[
 C_p(2+h)=\sum_{j=0}^{p-1}\binom{p+j}{2j+1}h^j.
\]
Then C_p(2+h)/p≡1 mod p for h∈pZ_p. Integrating D_p'=pC_p, the linear coefficient in D_p(2+h)−2 is p², the quadratic coefficient is divisible by p², coefficients of degrees 3 to p−1 are divisible by p, and the leading coefficient is 1. On differences with both h in pZ_p every nonlinear term has valuation strictly greater than v_p(x−y)+2. The sign-minus chart follows by parity. The divided map is an isometry congruent to the identity in its first digit, hence onto by successive digit lifting. Iteration gives the exact loss 2r for D_(p^r).

Now let A∈SL_2(Z_p), x=tr A in that chart. Put n=p^r and
\[
 R=p^{-r}\left(A^n-\tfrac12D_n(x)I\right).
\]
Cayley–Hamilton gives R=[C_n(x)/p^r](A−xI/2). The bracket is a unit congruent to 1 mod p by factoring C_n into the r successive C_p factors. Thus the marked traceless matrix loses only r digits before division, versus 2r for differences of traces.

In fact R with the marked sign e suffices to reconstruct the original A; no separate trace probe is needed. Write T=(D_n(x)−2e)/p^(2r)∈pZ_p. Then
\[
 R^2=\left(eT+p^{2r}T^2/4\right)I.
\]
This scalar function of T has a unique inverse on pZ_p by successive digits; the divided trace chart then recovers x, and the preceding unit recovers A−xI/2. This is an actual divided-operator comparison on a fixed complete integral frame. At p=3 the ordinary trace ball already contains critical points, e.g. x=−1≡2, so the same uniform chart cannot be assumed there.

For M=[[1,1],[1,0]] take A=M² with trace 3 in the minus chart at 5. Then
\[
 A^5=55A-21I,\qquad \mathrm{tr}(A^5)=123,\qquad 123+2=5^3 .
\]
Its first divided return is visible as (A^5+I)/5 mod5; the trace alone appears two digits later. This is the matrix half of the old golden normalization x=phi²+phi^-². The determinant-minus companion also retains the original basis by the elementary identity M^5=5M+3I.

## The first ramified critical point really is a fold

Let alpha=phi−1=2cos(2pi/5), and rho=sqrt(5) in Q_5(sqrt(5)). Here 2alpha²−3=−rho and D_5(alpha)=2. This point lies outside the Q_5 trace ball 2+5Z_5: alpha−2 has rho-valuation one. For h of rho-valuation s≥2, Taylor expansion gives
\[
 v_\rho(D_5(\alpha+h)-2)=3+2s,\qquad
 v_\rho(C_5(\alpha+h))=1+s .
\]
Indeed the first nonzero trace term is −5 alpha rho h², and each other term has strictly larger valuation. In the second-kind polynomial the linear term is −2 alpha rho h, and again all others are larger. The normalized trace is exactly a quadratic fold: divide by −5 alpha rho h², take the unique square root congruent to 1 mod rho, and use h times that root as a new coordinate. Its expansion is an isometry on rho²O (each higher term in its divided difference is divisible by rho), so both signs are realized throughout that chart. For the marked companion A(x), its off-diagonal in A(x)^5 records −C_5(x); the same divided difference argument after normalizing by −2 alpha rho recovers h uniquely. At the exact critical point if the *original matrix* is not fixed to companion form, all order-five conjugates have fifth power I; no observation of the bare return can replace the marked generator.

Thus the correct recovery data depends on the chart: an ordinary divided linear operator, a divided probe at a ramified fold, or the actual conductor extension at the glued polygon. They agree neither as observations nor as notions of Frobenius.
