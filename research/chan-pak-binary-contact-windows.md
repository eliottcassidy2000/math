# A single changed contact through 23 and every lower residue class

Use a transitive spine, two apices \(a\to b\), and letters \(2u_i+v_i\)
giving their respective win bits. A bar reverses the word and replaces
each letter \(d\) by \(3-d\). We count all ordinary Hamiltonian paths.

**PROVED.** Write \(P\) for the unpadded binary expansion of \(n\),
empty for zero, and use its digits as letters 0 and 1. The words
\[
 P\,0\,1021\,\overline P,\qquad P\,0\,1121\,\overline P
\]
have counts \(L(n),L(n)+2\), where
\[
 L(n)=24(2n+1)^2-1+6b(n)-2[n\text{ odd}],\qquad
 b(2x+j)=b(x)-j(x+[x\text{ odd}]),\quad b(0)=0.                \tag{1}
\]
At zero delete the leading source to recover the original strong
[23,25 pair](chan-pak-four-letter-quotients.md). At positive addresses
the extra zero supplies the needed factor two. For example, without
that zero the gain at \(n=1\) would be eight.

**PROVED with four finite profiles.** Allow three more short central
words. Fix an odd integer \(R\), a modulus \(M\ge1\), and a sufficiently
large real target \(X\). For an absolute constant \(C\), whenever
\[
                    (2M)^C\le D\le\sqrt X/100,
\]
there are \(\gg D/M\) distinct lower counts \(L\equiv R\bmod 12M\)
on **each side** of \(X\), with both \(L,L+2\) on the indicated side
within \(O(D\sqrt X)\) of the target. Thus for any fixed
\(0<\epsilon<1/2\) one may prescribe every odd lower residue modulo
\(M\le X^{\delta(\epsilon)}\) in windows of order \(X^{1/2+\epsilon}\).

In each pair **only one contact of \(b\) changes**. Both tournaments
are strong, have minimum feedback vertex set size two, and have
order \(O(\log X)\). For the 01021 and 10021 cores, deleting both endpoints
of the changed arc still leaves a directed triangle. These two
edits cannot be read as apex-edge reversals on a transitive spine.
For the other two cores those deletions do leave a transitive remainder.
The first and third rows alone give lower residues \(3,5,9,11\bmod12\),
hence together with the upper readings cover **every odd residue**
at one end or the other. In particular, for each prime target above
three, they allow the lower choice if it is \(2\bmod3\), and the upper
if it is \(1\bmod3\), without changing the error bound. These four families
have just \(\Theta(\sqrt X)\) distinct lower heights up to \(X\).
The residue theorem leaves an integer quotient and does not prove
Chan–Pak.

## Why the extra zero works

For arms \(P,Q\) with values \(x,y\), use \(P\,w\,\overline Q\).
Treat \(a\) and the sites of \(w\) as an ordinary block \(T\) with
tags recording wins by \(b\). The left arm beats \(T\), which beats
the right arm. The [ordinal transfer](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md)
gives the count
\[
 qxy+tx+cy+h(f(x)+f(y))+r[x\text{ odd}]+e[y\text{ odd}]+k,  \tag{2}
\]
where \(f(x)=x-[x\text{ odd}]+b(x)\). Here \(h,k\) count full paths
without and with \(b\). The number of ordered two-path covers of \(T\)
allowing empty slots is \(q\). For \(t\) require the first slot to end
at an untagged site, and for \(c\) the second to start at a tagged
site. The counts \(r,e\) are full paths starting untagged and ending
tagged, respectively. On a binary arm \(1+f(x)\) is the one-apex
count, by the weighted inversion formula. Indeed
\[
 b(x)=-\sum_{i<j}x_i x_j(2^{j-i-1}+[j=i+1])
\]
for bits indexed from the right. Thus \(b\) is even and
\(-x\le b(x)\le0\).

For completeness, in two ordered blocks \(U\to V\) with the same
apex, splitting a path before and after the apex gives
\(k_{UV}=h_V k_U+h_U(k_V-h_V)+c_Ut_V+e_Ur_V\).
With no \(V\) site before the apex the contribution is
\(h_Vk_U-(h_U-e_U)r_V\), correcting the cases where the last
\(U\) site enters the apex but the first \(V\) site cannot follow.
With some \(V\) before and no \(U\) after, the contribution is
\(h_U(k_V-h_V+r_V)\). With both crossings the slot choices are
independent, giving \(c_Ut_V\). Also \(c_{UV}=q_Vc_U+h_Uc_V\).
On the left arm \(c_P=x,\ e_P=[x\text{ odd}]\), and on the right
\(t_{\overline Q}=y,\ r_{\overline Q}=[y\text{ odd}]\).
Applying the identities twice gives (2).

All eight profiles have \(h=3\). Each pair of tuples lists
\((q,t,c,r,e,k)\). The last column gives the lower residues modulo 12
at \(x=y=n\) in order of \(n\bmod4\).

| Lower, upper | Lower profile | Upper profile | Residues |
|---|---|---|---|
| 01021, 01121 | 96,63,27,3,1,23 | 96,51,39,3,1,25 | 11,9,11,9 |
| 20, 30 | 12,9,0,3,0,3 | 12,6,3,2,1,5 | 3,3,9,9 |
| 10021, 10121 | 96,66,51,0,1,41 | 96,54,63,0,1,43 | 5,3,11,9 |
| 113032, 112032 | 192,120,162,0,0,109 | 192,132,150,0,0,111 | 1,7,1,7 |

The [checker](../04-computation/experiments/chan_pak_binary_contact_windows.py)
enumerates at most \(7!\) permutations per profile, retaining cuts
with increasing paths in the tournament orientation on both sides.
In every row the two \(t+c\) totals agree, as do the \(r+e\) totals.
Only \(k\) changes on the diagonal. In the first row the unrestricted
gain is \(2+12(y-x)\). Absorbing the extra zero into the left arm
doubles its binary address. Thus without that zero the gain at
addresses \(x,y\) would be \(2+12y-6x\). This proves (1).
For positive addresses the first and last spine sites make a triangle
with \(b\), and two central sites make a disjoint triangle with \(a\)
since its central win row contains a 1 before a 0. For the first and third rows the triangle of the final two core sites and \(a\) avoids the changed site. In the second and fourth rows deleting that site makes the win row of \(a\) nondecreasing. The first and
last sites also put \(b\) on a cycle containing the entire spine,
with \(a\) having both a win and a loss there. This proves the
structural claims.

## Three rays and an exact ternary recursion

For \(y=1,13,37\) and \(i\ge0\), use \(n=2\cdot4^i y\). The lower
heights are
\[
            A_y(i)=24(4^{i+1}y+1)^2-1+6b(y).
\]
They start in classes \(5,2,8\bmod9\), respectively. For \(i\ne j\),
\[
                 v_3(A_y(i)-A_y(j))=2+v_3(i-j).              \tag{3}
\]
Indeed \(y\equiv1\bmod3\), the sum of the two unsquared factors is
a unit, and \(v_3(4^t-1)=1+v_3(t)\) for \(t>0\) by cubing.
Consequently for each \(k\ge2\) the three rays at
\(0\le i<3^{k-2}\) hit each lower class \(2\bmod3\) modulo \(3^k\)
exactly once. To lift one more digit take \(i+j3^{k-2}\) with
\(j=0,1,2\). This is an exact residue recursion. The exponential
growth of the heights makes this decoder expensive for placement.

## A uniform estimate including mixed moduli

Here is a direct extension of the
[odd-conductor carry estimate](chan-pak-carry-sieve.md) using the
[dyadic Fourier block](chan-pak-two-recursions-and-exact-counts.md).
Put \(B(n)=b(n)/2\) and \(e(t)=\exp(2\pi i t)\). Let \(m\) consecutive
digits of \(n\) be independent fair bits with the others fixed. For
\(Q>1,\ (d,Q)=1\), and any integer \(A\), one has
\[
 \left|\mathbb E e\left(\frac{d}{Q}(B(n)+An^2)
               +\sum_i\lambda_i n_i\right)\right|
       \le 2^{-c m}\qquad(m\ge C_0\log(2Q))                  \tag{4}
\]
for absolute positive constants, uniformly in real \(\lambda_i\).
Write \(Q=2^s q\) with \(q\) odd. Split the rational part into
dyadic and odd phases by the Chinese remainder theorem, with unit
numerator at each nontrivial denominator. Fix the lowest \(s\)
free bits if necessary, so that \(n^2\bmod 2^s\) is fixed.
All conditioning below keeps bounds uniform in the conditioned bits.

**Large dyadic part, \(s\ge4\log_2 q\).** Here \(s\ge1\).
Use repeated pairs of \(s\)-bit groups separated within each pair
by one fixed digit and between pairs by \(s+1\) fixed digits.
Condition on unused bits. In \(B\) the mixed coefficient at
distance \(d'\ge2\) is \(-2^{d'-2}\), so dyadic interactions between
pairs vanish. Across the two groups of a pair the dyadic kernel is
\[
                       e(u z t/2^s),
\]
where \(u\) is odd, \(z\) is the forward value of the higher group
and \(t\) the reversed value of the lower. With uniform probability
weights this Fourier matrix has operator norm \(2^{-s/2}\).

Separate each group into classes of its forward value modulo \(q\).
For a fixed choice of classes, the odd interaction of any two groups
is a unary phase on the lower group, since the higher one enters by
its forward value in both \(B\) and \(n^2\). Remaining within-group
phases have unit modulus. For each pair the operator bound is multiplied
by the square roots of the two class probabilities. Summing over all
classes costs at most \(q\) per pair by Cauchy–Schwarz. The resulting
factor \(q2^{-s/2}\le2^{-s/4}\) per pair proves (4), since we can
pack \(\gg m/s\) pairs.

**Large odd part, \(s<4\log_2 q,\ q\ne3\).** Write
\(Q_0=q/\gcd(q,3)>1,\ r=\lceil\log_2 Q_0\rceil\).
Use groups in order of increasing bit index
\(X_1,Y_1,X_2,Y_2,\ldots\) of lengths \(r,r+1\) respectively,
with \(s+1\) fixed digits between successive groups. This extra
space kills all dyadic intergroup interactions. There are
\(\gg m/r\) pairs since \(s=O(r)\).
Cauchy–Schwarz in the \(Y\)'s and independent copies \(X,X'\)
bound the squared expectation by
\(\mathbb E_{X,X'}\prod_{i\in Y}|\cos(\pi C_i)|\).
Indeed the phases purely in \(Y\) cancel and the remaining phase is
linear in those bits. For the odd numerator \(a\) coprime to \(q\)
and \(\Delta_j=X_j-X'_j\) at \(X\) sites, throughout a given
\(Y\) group one has
\[
 C_i=T2^i-\frac a q\sum_{j>i}\Delta_j 2^{j-i-2}\pmod1.
\]
Only \(X\) sites occur in the sum. \(T\) absorbs all lower sites
and the ordinary quadratic interaction. Thus the first \(r\)
consecutive differences \(2C_i-C_{i+1}\), read from high to low,
are consecutive doublings modulo one, starting at a multiple of
\(1/Q_0\). The factor 3 comes from \(2-1/2\).
Conditional on all higher groups and the copy \(X'\), the next
\(X\) group enters this starting numerator as an invertible multiple
of an \(r\)-bit integer modulo \(Q_0\). Each atom has mass at most
\(2/Q_0\). Omit the top \(Y\) group.

For clarity, writing \(\|t\|\) for distance to an integer,
\(|\cos\pi t|\le\exp(-2\|t\|^2)\).
The sum of squared norms of the differences is at most ten times
the sum for the \(C_i\)'s. Hence a group contributes at most
\(\exp(-\sum_{j<r}\|2^j t/Q_0\|^2/5)\) for its starting numerator
\(t\). Each change between adjacent bits in the first \(r\) binary
fraction digits contributes at least \(1/16\) to that sum.
The \(Q_0\) prefixes are distinct. Counting by their changes gives
mean at most \(4(1+\exp(-1/80))^{r-1}/Q_0\), exponentially small
in \(r\) for large \(r\). For bounded \(r\) the atom bound keeps
positive mass off zero, giving a uniform factor below one.
These bounds can be integrated from lowest to highest group
because the differences eliminated all lower variables.

**Remaining odd order \(q=3,\ s\le6\).** Modulo 3 the nonadjacent
part of the kernel, meaning the term \(2^{j-i-2}\) also used at
distance one, is separable since \(2^{-1}=2\). Precisely,
\[
 B(n)\equiv -n^2/8-\tfrac12\sum_i n_i n_{i+1}
              +\text{linear terms}\pmod3.
\]
Expand the phase in \(n^2\bmod3\) as at most three additive characters
of \(n\bmod3\) with coefficients bounded by one. Use disjoint adjacent
pairs separated by \(s+1\) fixed bits. The only remaining mixed terms
are within pairs. Each has a nonzero order-three part from adjacency
and a dyadic part of order at most 64. Its two-by-two phase matrix
has normalized operator norm strictly below one, since the matrix
has rank two and normalized squared Frobenius norm one. There are
only finitely many such matrices up to unary phases. Multiplying
over \(\gg m\) pairs proves (4).

## From a residue to a window

By the table, choose a row and \(j\bmod4\) with
\(L(j)\equiv R\bmod12\), using \(L\) for that row's lower height.
On \(n\equiv j\bmod4\) the integer
\((L(n)-L(j))/12\) equals
\[
         B(n)+(q_{\rm row}/12)n^2+\text{linear and constant terms}.
\]
Here \(q_{\rm row}/12\) is integral. On any aligned \(m\)-bit interval
of \((n-j)/4\), Fourier inversion using (4) at the reduced conductor
of each nonzero character gives proportion \(1/M+O(2^{-cm})\)
in the required class. The case \(M=1\) is immediate.

Choose such an interval with \(2^m\asymp D\) and all addresses on
the desired side at distances between \(D/2\) and \(D\) from
\(\sqrt{X/q_{\rm row}}\). An interval of length \(D/8\) in
\((n-j)/4\) contains a dyadic interval of comparable length.
Taking \(C\) sufficiently large ensures at least \(2^m/(2M)\)
hits. The formula \(L(n)=q_{\rm row}n^2+O(n+1)\) places both
heights strictly on the required side at distance \(O(D\sqrt X)\).
The values are strictly increasing within each row since
\(-n\le b(n)\le0\), the linear coefficient is positive, and
\(q_{\rm row}\ge12\). This finishes the count and also explains
the square-root limit of these particular families.

## Replay

The two independent controls are full subset path counting for small
unequal arms and a three-slot enumeration for the first 128 equal
addresses of every row. The ternary coverage replay goes through \(3^7\).

    python3 -B 04-computation/experiments/chan_pak_binary_contact_windows.py
    python3 -OB 04-computation/experiments/chan_pak_binary_contact_windows.py
