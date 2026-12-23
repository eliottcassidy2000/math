# Reversal energy and a prime deficit for the binary Chan–Pak profiles

**PROVED.** The two profiles A and C in the
[unrestricted sevenfold window](chan-pak-seven-unrestricted-cube-root.md)
miss a positive fraction of the primes even when **either** end of
the successor pair is accepted. Their upper relative density in the
primes is at most
\[
 80\left(\frac{\log(120/91)}{29}+\frac{\log(648/557)}{91}\right)
       =0.89615677\ldots .
\]
For just the lower reading the bound is half this. For the
[relabelled 23 pair](chan-pak-23-pollock-contact-squares.md) the
lower reading alone has upper relative density at most
\[
                 40\frac{\log(50/41)}9=0.88200417\ldots .
\]
All bounds hold in each fixed reduced residue class of **odd** modulus,
including 17, and in any interval \((cX,dX]\) with fixed \(0\le c<d\)
as \(X\to\infty\). In particular both displayed bounds are strictly
below \(16/17\). This is a numerical comparison. No planar degree
inequality is used in the proof.

The unrestricted window already counts presentations of ordinary
integers. A deficit among all odds alone gives no deficit among primes.
We strengthen the [odd-conductor digit estimate](chan-pak-carry-sieve.md)
by using the sixth moment of a matrix indexed by the binary carry state.
The quantitative input is enough to sieve out to a level arbitrarily
close to \(X^{1/10}\).

## 1. The precise family

Let \(\epsilon(x)=x\bmod2\) and
\[
 P(0)=0,\qquad P(2x+j)=P(x)+j(x+\epsilon(x)),\qquad j=0,1.
\]
For any fixed profile
\[
 F(n)=k+(h+t)n-hP(n)-\alpha\epsilon(n),\qquad n\ge0,
\]
with \(h,t>0\) coprime integers, \(k,\alpha\) integers, put
\(\mu(h,t)=\log(1+h/t)/h\). All logs without a subscript are natural.
Each profile costs at most \(40\mu(h,t)\) in upper relative prime
density. For a fixed finite menu add these costs, counting translations
separately. The relevant instances are

| reading | \(k\) | \(h\) | \(t\) | \(\alpha\) |
|---|---:|---:|---:|---:|
| relabelled 23 | 23 | 9 | 41 | 2 |
| A | 49 | 29 | 91 | 0 |
| C | 315 | 91 | 557 | 0 |

The upper endpoints add two to \(k\). The accompanying \(7p\) in A
and C contributes no large primes. All addresses are allowed.
The theorem gives no obstruction to additional families unless the
sum of the costs remains below one.

## 2. Triple sums of a word and its reversal

Let \(N=2^r\) and let \(R(u)\) reverse the \(r\) binary digits of
\(0\le u<N\), keeping leading zeros. Let \(E_r\) count ordered sextuples
\((u_1,u_2,u_3,v_1,v_2,v_3)\) for which
\[
              \sum_i u_i=\sum_i v_i,\qquad
              \sum_i R(u_i)=\sum_i R(v_i).
\]
Then
\[
                          E_r\le (401/20)^r .                  \tag{1}
\]

Read columns from low to high. The signed column sum \(s\) is in
\([-3,3]\) with multiplicity \(\binom6{3+s}\). If the two carries on
the left of a column are \((a,b)\) and those on the right are
\((c,d)\), the equations are
\[
                       s=2c-a=2b-d .
\]
Both carries are zero at both outer boundaries. Indeed the first
equation transports the ordinary carry from low to high, the second
the reversed carry from high to low. Each is integral by successive
division by two from its starting boundary when the corresponding sum
vanishes. Conversely the equations telescope to the two required
equalities. An integral carry has absolute value at most two by
induction from its starting boundary.

In lexicographic order the states reachable from zero are
\[
 (-2,1),(-1,-1),(-1,2),(0,0),(1,-2),(1,1),(2,-1).
\]
The transition matrix, obtained by testing the equations above, is
\[
 D=\begin{pmatrix}
 0&0&20&6&0&0&0\\
 1&15&0&0&0&0&0\\
 0&0&0&0&0&1&0\\
 0&0&6&20&6&0&0\\
 0&1&0&0&0&0&0\\
 0&0&0&0&0&15&1\\
 0&0&0&6&20&0&0
 \end{pmatrix}.
\]
For \(w=(310,70,4,1000,4,70,310)^{\mathsf T}\) one has
\(20Dw\le401w\) entrywise. The central diagonal entry of \(D^r\)
is \(E_r\), proving (1). Merely counting zero signed sum in each
column would give \(20^r\), an underestimate already at \(r=4\)
because the signed word \((2,-3,-3,2)\) has both weighted sums zero.

## 3. A matrix bound for one block

Write \(e(z)=\exp(2\pi i z)\). Fix an odd integer \(Q>1\), a unit
\(b\bmod Q\), and \(r=\lfloor\log_2 Q\rfloor\). A block of \(r\)
binary digits changes the prefix value \(x\) to \(Nx+u\). The exact
increment is
\[
 P(Nx+u)-P(x)=P(u)+xR(u)+\epsilon(x)[u\ge N/2].                \tag{2}
\]
The recurrence proves this by summing the prefix contributions to
each new one-bit. The extra adjacency test sees the prefix only at
the first new bit. Hence the initial state need only be read modulo
\(2Q\). Consider the operator on ordinary counting-measure
\(\ell^2(\mathbb Z/(2Q))\)
\[
 Tf(x)=N^{-1}\sum_{u<N}
 e\left(\frac bQ(xR(u)+\epsilon(x)[u\ge N/2])+\psi(u)\right)
 f(Nx+u),
\]
where the sum starts at zero. The real phase \(\psi\) is arbitrary.
We claim
\[
                  \|T\|^6\le 192(401/640)^r .                 \tag{3}
\]

Bound the sixth power of the operator norm by
\(\operatorname{tr}((TT^*)^3)\). In the expansion use rows
\(x_1,x_2,x_3\) cyclically, with \(x_4=x_1\), and at each step
equal terminal states
\[
 N x_i+u_i\equiv N x_{i+1}+v_i\pmod{2Q}.
\]
Put \(d_i=x_{i+1}-x_i\). Necessarily
\(\sum_i(u_i-v_i)\equiv0\bmod 2Q\). For a fixed sextuple there
are at most eight choices of the three differences, since
\(\gcd(N,2Q)=2\). Retain only those with sum zero modulo \(2Q\).
For each such choice sum \(x_1\) at fixed parity, so that all three
parities are fixed. Its only variable phase has slope
\[
                  (b/Q)\sum_i(R(u_i)-R(v_i)).
\]
The geometric sum vanishes unless the reversal sum difference is zero
modulo \(Q\), using that \(2b\) is a unit. Bound the surviving sums
over the two parities by \(2Q\).

In the box \([0,3N-3]^2\) of exact triple sums, a residue pair
modulo \((2Q,Q)\) has at most six lifts. Cauchy–Schwarz in each such
cell bounds the number of sextuples satisfying the two congruences
by \(6E_r\). Consequently
\[
 \|T\|^6\le N^{-6}\cdot8\cdot2Q\cdot6 E_r
          \le192(401/640)^r ,
\]
as \(Q<2N\). The exponent
\(\lambda=\log_2(640/401)/6\) is strictly greater than \(1/9\),
since \(4\cdot401^3<640^3\). This small margin is used below.

## 4. Divisibility on a long free interval of digits

Fix any \(\theta<1/10\), \(\theta>0\), and small \(\eta>0\) with
\(10\theta<1-2\eta\). Let \(m=\lfloor(1-2\eta)\log_2 X\rfloor\).
Allow any \(m\) consecutive bits of \(n\) to vary independently and
uniformly, holding the others fixed. There is \(\gamma>0\) such that
for all odd \(1<q\le X^\theta\), \(\gcd(a,q)=1\),
\[
             |\mathbb E e(aF(n)/q)|\ll q^{-1}X^{-\gamma}.      \tag{4}
\]
The constant may depend on the fixed profile and exponents.

The conductor of the \(P\) term is \(Q=q/\gcd(h,q)\), so \(Q\ge q/h\).
All interactions of fixed bits with free bits are linear in the free
digits by (2), or by expanding \(P\) as a quadratic in the digits.
Thus when \(Q>1\) it suffices to bound a unit phase of \(P\) modulo
\(Q\) on a free word with arbitrary linear digit phases. Take
\(r=\lfloor\log_2 Q\rfloor\), \(j=\lfloor m/r\rfloor\ge10\) for
large \(X\). Condition on the leading leftover bits, absorbing any
new linear terms. Read the remaining \(j\) blocks from high to low
via (2), including \(bP(u)/Q\) and the linear phases in each \(\psi\).

The first block starts at a fixed state, so its row has norm
\(N^{-1/2}\) by distinctness of its \(N\) terminal states. The final
vector of ones has norm \(\sqrt{2Q}\), costing less than two together.
For \(r\) sufficiently large each of the other \(j-1\) blocks costs at
most \(2^{-\lambda' r}\) by (3), with a fixed \(1/9<\lambda'<\lambda\).
Since \(j-1\ge9\) and \((j-1)r\ge 9m/11\), the total is
\[
 \ll 2^{-r}2^{-(\lambda'-1/9)(j-1)r}\ll q^{-1}X^{-\gamma}.
\]

For bounded \(Q>1\) use blocks of length
\(s=\lceil\log_2(2Q+2)\rceil\) and the supremum norm.
In every row the inputs \(0,2Q\) give the same terminal state, as
do \(1,2Q+1\). The phase differences of the two pairs differ by
\(b/Q\bmod1\), because all unary digit terms cancel and
\[
           P(2Q+1)-P(2Q)-P(1)+P(0)=Q+1 .
\]
At least one pair thus has relative phase at distance at least
\(1/(2Q)\) from zero modulo one, giving a strict contraction
depending only on \(Q\). Iteration proves (4) for these finitely
many conductors. When \(Q=1\), \(q\mid h\) and the linear slope
\(h+t\) is a unit modulo \(q\). Fix the low bit if free. The
remaining digits give a geometric sum of normalized size
\(O(q2^{-m})\), sufficient since \(q\le h\).

By Fourier inversion, grouping characters by reduced conductor, every
residue \(z\) modulo an odd \(D\le X^\theta\) has probability
\[
         D^{-1}+O\big(D^{-1}\tau(D) X^{-\gamma}\big),          \tag{5}
\]
where \(\tau\) counts divisors. Each conductor \(q>1\) contributes
at most \(q\) characters. The estimate is uniform over the fixed bits.

## 5. Counting prime readings

First put all addresses with \(cX<F(n)\le dX\) inside a disjoint
union of blocks of the type in section 4 with total cardinality
\[
                  L=(d-c)\mu(h,t)X+o(X).                      \tag{6}
\]
Here is the argument to keep the loss explicit. The binary fraction
\(R_\infty(n)=\sum_{i\ge0} n_i2^{-i-1}\), with bit zero least
significant, gives
\(P(n)=nR_\infty(n)+O(\log(2+n))\) by multiplying out the digits.
The pairs with upper index greater than lower give exactly the power
weights, the remaining terms and adjacency corrections cost a bounded
amount per digit. In particular \(n=O(X)\) in the window since \(t>0\).
Put \(J=2^{\lfloor\eta\log_2 X\rfloor}\), \(n=Ju+v\), \(0\le v<J\).
Then
\[
 F(n)=Ju\,s_v+O(J+X/J),\qquad s_v=h+t-hR_\infty(v)\ge t.
\]
For each \(v\) take the integer interval of nonnegative \(u\) given
by the enlarged window for \(Ju\,s_v\), adding the indicated error
at both ends with a sufficiently large constant. Round outwards to
aligned blocks of \(2^m\) integers in \(u\). The total boundary cost
is \(O(J+X/J+J2^m)=o(X)\). The \(R_\infty(v)\) run through the mesh
of step \(1/J\) once, and the integral of \(1/(h+t-hy)\) over
\(0\le y\le1\) is \(\mu(h,t)\), proving (6).

Fix a positive odd modulus \(s\) and a unit class \(a\bmod s\), allowing
\(s=1\). Choose any \(0<\delta<\theta\), \(z=X^{\delta/2}\).
For all squarefree \(f\le z^2\) coprime to \(2s\), the number of
addresses in these blocks with \(F(n)\equiv a\bmod s,\ f\mid F(n)\)
is
\[
                \frac L{sf}+O_s\left(\frac{L\tau(f)}f
                                            X^{-\gamma}\right) \tag{7}
\]
by (5) and the Chinese remainder theorem, since \(sf\le X^\theta\)
eventually.

For clarity, the following upper sieve keeps its leading constant.
Use the set \(\mathcal D\) of squarefree \(e\le z\) coprime to \(2s\).
Write \(\mu_{\rm M}\) for the Möbius function and \(\varphi\) for
Euler's totient. Put
\[
 G=\sum_{e\in\mathcal D}1/\varphi(e),\qquad
 y_e=\mu_{\rm M}(e)/(G\varphi(e)),\qquad
 \lambda_i=i\sum_{i\mid e,\ e\in\mathcal D}\mu_{\rm M}(e/i)y_e
 \quad (i\in\mathcal D).
\]
Then \(\lambda_1=1\), \(|\lambda_i|\le i/\varphi(i)\le\tau(i)\),
and \(\sum_{e\mid i,\ i\in\mathcal D}\lambda_i/i=y_e\) by inversion.
Thus
\[
 \sum_{i,j\in\mathcal D}\frac{\lambda_i\lambda_j}{[i,j]}
          =\sum_{e\in\mathcal D}\varphi(e)y_e^2=1/G,
\]
where \([i,j]\) is the least common multiple. This uses
\(\gcd(i,j)=\sum_{e\mid i,\ e\mid j}\varphi(e)\).
For prime readings above \(z\), the weight
\((\sum_{i\in\mathcal D,\ i\mid F(n)}\lambda_i)^2\) is exactly one
and it is nonnegative everywhere. Summing over the class \(a\bmod s\)
by (7) therefore costs at most
\[
                 L/(sG)+o(X/\log X).
\]
Indeed each squarefree least common multiple \(f\) occurs in at most
\(\tau(f)^2\) pairs. The errors sum to
\(O_s(LX^{-\gamma}\sum_{f\le z^2,\ f\text{ squarefree}}
\tau(f)^5/f)\). The sum is at most \((1+\log(z^2))^{32}\) by
assigning each distinct prime to one of 32 labelled factors and
bounding their separate harmonic sums.

Finally, \(1/\varphi(e)\) for squarefree \(e\) is the sum of the
reciprocals of all positive integers with radical \(e\), by geometric
series. Consequently \(G\) dominates the harmonic sum up to \(z\)
restricted to integers coprime to \(2s\), equal by inclusion-exclusion
to \((\varphi(s)/(2s))\log z+O_s(1)\). Counting each small prime
just once costs at most \(z\). Thus the number of distinct primes
represented in the class and interval is at most
\[
 \left(\frac{4\mu(h,t)}{\delta}+o(1)\right)
                  \frac{(d-c)X}{\varphi(s)\log X}.
\]
The denominator for relative density is asymptotic to
\((d-c)X/(\varphi(s)\log X)\) by the
[CITED prime number theorem in progressions, DLMF 27.12.8](https://dlmf.nist.gov/27.12#E8).
Take the limsup for each fixed \(\delta\), then let \(\delta\) approach
\(1/10\) from below, choosing \(\theta\) in between each time.

**Consequence.** For a fixed menu with these coprime profiles, a
necessary condition to realize every sufficiently large prime is
\(\sum\mu(h,t)\ge1/40\). This includes the case of choosing the
profile separately after seeing the target. A fixed integer offset
changes the profile and counts again in this sum. The bound can be
vacuous when both ends of the 23 profile are used. No inference is
made about a menu growing with \(X\), a correction joining two
independent addresses, or arbitrary tournaments. Exact Chan–Pak
coverage remains **OPEN**.

**FINITE-EXACT checks.** The [checker](../04-computation/experiments/chan_pak_reversal_energy_sieve.py)
reconstructs the two-carry matrix, compares its return counts with
direct triple sums, tests (2) against a digit recurrence, checks the
cyclic trace constraints on small odd conductors including composite
ones, and verifies the sieve quadratic form over rationals. The
density comparisons use rational bounds for the logarithms.

    python3 -B 04-computation/experiments/chan_pak_reversal_energy_sieve.py
