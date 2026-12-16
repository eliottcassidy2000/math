# The exact average wheel density of the right ramp

The [near-minimal right-ramp band](https://github.com/eliottcassidy2000/math/blob/4f483434363849cf6a6730d35500c2e6fc91eaf1/research/gilbreath-even-right-ramp-exact-near-minimal-band.md) classifies which shifts \(c\) pass local admissibility. The following formula instead counts allowable **starting residues**, averaged over a full period of \(c\), including the exact correction where the three exceptional endpoints overlap.

Let the base offsets be \(f_c(k)=k^2+(2c-1)k\) for \(0\le k\le P-3\), and let \(K=(P-2,P-1,P)\) and \(E=(2,2(P-1),(P-4)(P+3))\) denote the three tail indices and their added shifts in physical gap units. For an odd prime \(p\le P-2\) the base covers the full quadratic image. Write \(\chi\) for the quadratic character mod p with \(\chi(0)=0\). Define
\[
A_i=\begin{cases}
0 & E_i=0\bmod p,\\
(p-\chi(-E_i))/2 & \text{otherwise},
\end{cases}
\quad
B_{ij}=[\,\chi((\delta^2+E_j-E_i)^2+4E_i\delta^2)=-1\,],
\quad \delta=K_j-K_i.
\]
Let \(T=[\,P^2-5P-4=0\bmod p\ \text{and}\ \chi((2P-3)^2+8)=-1\,]\). Then the exact number of pairs \((c,x)\bmod p\) for which no designated endpoint \(x+f_c(k)\) (with the tail shifts understood) vanishes is
\[
p(p-1)/2-\sum_i A_i+\sum_{i<j}B_{ij}-T.
\]
This applies also at p=3,5,7 provided the full quadratic prefix is present. For a squarefree wheel made of such primes the unrestricted two-parameter count is the product of these factors by CRT. It is not a count over a single truncated \(c\)-interval.

**Proof.** Complete the square with \(a=2c-1\); a tail endpoint at \(K_i\) adds a new forbidden start exactly when \((a+2K_i)^2+4E_i\) is nonsquare. The base itself always forbids \((p+1)/2\) starts. As c varies, \(a+2K_i\) ranges over the field. For \(E_i\ne0\), the number of solutions to \(y^2-z^2=4E_i\) is \(p-1\) by factoring the difference, so \(\sum_z\chi(z^2+4E_i)=-1\); the zero count is \(1+\chi(-E_i)\). These give \(A_i\). For two tails to add the *same* new forbidden start, equality of their offsets forces \(a+2K_i=-(\delta^2+E_j-E_i)/\delta\), a single possible value. Substituting and multiplying the discriminant by \(\delta^2\) gives \(B_{ij}\). The two consecutive collision equations coincide exactly when \(E_3-2E_2+E_1+2=P^2-5P-4=0\bmod p\). Their common endpoint lies outside the quadratic image exactly when \((2P-3)^2+8\) is nonsquare. Inclusion–exclusion gives the stated correction.

**Checks and search consequence.** Direct enumeration agrees on 191 pairs with \(P=16,32,64,128,256,512\) and \(11\le p\le P-2\); the triple correction is nonzero at \(P=64,p=41\). At width 16 the local totals over all c are 41 at 11 and 59 at 13. Among the eight actual band shifts \(c=(1,2,4,7,8,11,13,14)\), the numbers of allowable start classes modulo \(3\cdot5\cdot7\cdot11\cdot13=15015\) are respectively \(30,16,24,60,20,120,48,60\). Thus shift 11 has four times the admissible start density of the height-optimal shift 1 under that wheel (while its peak/span are worse). To reproduce the counts, for each c and p insert the P+1 offsets into a residue set and subtract its size from p. The density is for endpoint screening only; it accounts neither for the remaining primes nor for absence of primes at omitted offsets.
