# The first carry mismatch between two complete Pascal families

**PROVED.** Passing from Fermat index \(n\) to \(n+2\) quadruples both the word length and the number of Pascal masks. The XOR over **all** the masks agrees on an initial interval of inputs. Its first disagreement for the signed-weight read is exactly
\[
                         \boxed{(2^{2^n}+5)/3}.
\]
This is an identity for the actual carries independent of primality. It extends the [initial cancellation at one fixed modulus](fermat-earlier-phases.md#compulsory-rank-loss-for-the-32-pascal-masks) to a change of modulus. The result below includes a formula past the first mismatch and a rank bound from short positive Collatz starts.

## Two nested XORs

Let \(n\ge2,\ k=2^n,\ A=2^k,\ P=A+1=F_n\). The masks are
\[
 \mathcal U_n=\left\{\prod_{j\in I}F_j:I\subseteq\{0,\ldots,n-1\}\right\}.
\]
They are the \(k\) binary integers with set bits at the submasks of a single \(e<k\), by expanding the product for the set bits of \(e\). They are distinct, their largest member is \(A-1\), and complementation sends \(u\) to \(d=(A-1)/u\) in the same family. Every member is a unit modulo \(P\).

Use binary digit parity \(t\) on nonnegative integers. Write \(h_P(x)=t((x\bmod P)-1)\) for \(P\nmid x\), taking the positive representative. Define
\[
 H_n(x)=\bigoplus_{u\in\mathcal U_n}h_P(ux),\qquad
 M_n(x)=H_n(x)+H_n(3x).
\]
All function sums here are binary. By the [Rule 90 carry formula](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue), \(M_n\) is the XOR of signed-weight parities of the masked states. Doubling flips every \(h_P\) by the complemented rotation, so both reads are unchanged under doubling. Write \(D_n=H_n+H_{n+2}\) on the common domain.

Then
\[
 \begin{aligned}
 D_n(x)&=0 && (1\le x\le A),\\
 D_n(A+c)&=v_2(c+1)+v_2(c-1)\big(1+I_n(c)+I_n(c-1)\big)\pmod2
      &&(3\le c<A/2,\ c\text{ odd}),\\
 I_n(b)&=[F_j\mid b\text{ for some }0\le j<n].
 \end{aligned}\tag{1}
\]
Divisibility is by the **whole** earlier Fermat number. For example, a factor of \(F_5\) alone is insufficient for this count.

At \(c=5\) the value in (1) is one regardless of the two indicators. In fact this holds at **every** \(c\equiv5\bmod8\) in range. Since \(A\equiv1\bmod3\), the only multiple of three strictly between \(A\) and \(A+5\) is \(A+2\), which halves into the agreement interval. Thus
\[
 M_n(x)+M_{n+2}(x)=D_n(x)+D_n(3x)
\]
first equals one at \(x=(A+5)/3\). This first input is itself the odd leg of a primitive triple on the [consecutive-parameter spine](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation).

## The four lifts of a single mask

Put \(W=A^2,\ P'=W^2+1=F_{n+2}\). Group the four lifts of the old mask \(u\) into
\[
 C(z)=h_{P'}(z)+h_{P'}((1+W)z)
      +h_{P'}((1+A)z)+h_{P'}((1+W)(1+A)z),
             \qquad z=ux.
\]
We calculate the bit \(E(z)=1+C(z)+h_P(z)\). The constant one cancels in the sum over all \(k\) old masks, so \(D_n(x)=\bigoplus_u E(ux)\).

For odd \(x\), divide it by \(d=(A-1)/u\) with positive remainder, writing
\[
 x=ad+r,\quad 1\le r\le d,\quad b=ru,\qquad
 z=a(A-1)+b,\quad B=b(A+1).
\]
First suppose \(0\le a<A-1,\ 2a<B\) and \(P\nmid x\). Then \(0<z<W\), \(0<B<W\), and
\[
 (A+1)z=aW+B-a,\qquad
 (1+W)(A+1)z\equiv BW+B-2a\pmod{P'}.
\]
Both right sides are the actual positive representatives. The first two terms of \(C\) sum to \(t(z)\) because \((1+W)z-1=zW+(z-1)\). Also \(t(B)=0\) by the two identical blocks. Hence
\[
        C(z)=t(z)+t(a)+t(B-a-1)+t(B-2a-1).                    \tag{2}
\]
As \(b-a\) is odd and \(b-2a\equiv z\bmod P\) is nonzero modulo \(P\), the following three cases suffice in the ranges used below, where \(-A<b-2a\).
\[
 E(z)=
 \begin{cases}
 0 & b>2a,\\
 v_2(b)+v_2(2a-b)\pmod2 & a<b<2a,\\
 v_2(a)+v_2(a-b)+v_2(2a-b)\pmod2 & b<a .
 \end{cases}                                                \tag{3}
\]
To see this split the three digit parities in (2) into blocks of \(k\) bits. If \(b>2a\), the high blocks are \(a,b,b\) and \(h_P(z)=t(b-2a-1)\), leaving \(t(b-a)+t(b-a-1)=1\) in \(C+h_P\). If \(a<b<2a\) the last high block becomes \(b-1\) and \(h_P(z)=t(A+b-2a)\). This introduces the two differences at \(b,A+b-2a\). If \(b<a\), the high blocks are \(a-1,b-1,b-1\) and the three differences occur at \(a,A+b-a,A+b-2a\). In each case use \(t(m)+t(m-1)=1+v_2(m)\bmod2\) and \(v_2(A-m)=v_2(m)\) for \(0<m<A\).

For odd \(1\le x\le A-1\), \(a<u\le b\), so the block conditions hold. The middle case requires \(b=u\) since \(b\) is a multiple of \(u\). Then \(b\) and \(2a-b\) are odd. Thus **each** \(E(ux)=0\). Doubling invariance of the sum handles every even input in the first interval.

## Which masks break after the boundary?

Take \(x=A+c\) in (1). For \(d>1\) we have \(d\ge3\), \(u\le A/3\) and \(a=u+\lfloor c/d\rfloor<3u/2\) since \(c\le (A-2)/2\). Thus the block conditions still hold. Only \(r=1,2\) can contribute by (3).

* At \(r=1\) we have \(d\mid c,\ b=u,\ a=u+c/d\). Then \(a-b\) and \(2a-b\) are odd, and \(v_2(a)=v_2(c-1)\) from \(ad=A+c-1\).
* At \(r=2\) we have \(d\mid c-1,\ b=2u,\ a=u+(c-1)/d\). Here \(v_2(b)=1\) and \(v_2(2a-b)=1+v_2(c-1)\).

Conversely these divisibilities force the indicated remainders. For either integer \(m=c,c-1\), the number of nonempty products \(d\) dividing \(m\) is \(2^s-1\) when \(s\) individual labels divide it, by their pairwise coprimality. Its parity is \(I_n(m)\).

The last mask, \(d=1\), crosses a second block boundary. Put \(v=(c-1)A-c,\ y=A+c\). Then \(z=W+v,\ (A+1)z=y(W-1)\). The other two representatives are \((v+1)W+v-1\) and \(P'-2y\). The four reads in the order defining \(C\) are
\[
 1+t(v-1),\quad t(v+1)+t(v-2),\quad
 t(y-1)+t(y)=1,\quad t(2y-1)=t(c-1).
\]
Here complementation of an even-length block preserves parity. Similarly \(h_P(z)=t(A-2c+2)=1+t(c-2)\). Splitting \(v-1,v+1,v-2\) at \(A\) gives the sum of their three parities as \(t(c)+t(c+1)\). Hence
\[
 E(z)=t(c)+t(c+1)+t(c-1)+t(c-2)
                  =v_2(c+1)+v_2(c-1)\pmod2.
\]
Combining the masks proves (1).

## A prescribed time of disagreement

For \(n\ge3\) take the largest \(j\) with \(3^j\le A/16\). Among \(5,13,\ldots,A/2-3\) there is a \(c\) with \(3^j\mid A+c\) since 8 is invertible modulo \(3^j\) and the list contains \(A/16\) consecutive terms of this progression. Thus there is an **odd start \(s<72\)** given by \(s=(A+c)/3^j\), using \(3^j>A/48\). For \(0\le t<j\), \(3^ts\le(A+c)/3<A\), whereas \(D_n(3^js)=1\). So
\[
 \begin{split}
 (M_n+M_{n+2})(3^ts)&=0\quad(0\le t<j-1),\\
 (M_n+M_{n+2})(3^{j-1}s)&=1.
 \end{split}
\]
The first \(j\)-square Hankel block of this difference has zeros before its antidiagonal and ones on it. The two individual ranks therefore sum to at least \(j\), without any prime hypothesis. For each finite length the same observation holds on positive Collatz paths starting at \(1+4^B us\) for each mask with \(B\) larger than the horizon. The odd steps give \(1+4^{B-t}3^tus\), losing only a rotation in the measurement.

The functions \(M_n(x)+M_{n+2}(x)\) for \(n\ge2\) are also independent as rows on positive integer inputs, extending a read by zero wherever its modulus divides the input. Indeed the first disagreement positions give triangular minors of every finite size. This last rank is across widths and inputs. The outstanding [temporal rank question](fermat-marked-cycles.md) is at one fixed width.

## One modulus and one squared Pythagorean leg

**PROVED.** The mismatch can be realized at a **single modulus** \(F_{n+2}\) for every \(n\ge4\). In its Pascal product replace just the factor \(J=F_{n-1}=1+2^{k/2}\) by its ordinary square \(J^2\). In the [ternary Pythagorean tree](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation) this is precisely one squaring of the odd leg. There is an odd start \(s<72\) for which the resulting signed-weight XOR has an invertible initial \(j\)-square Hankel block, where
\[
        j=\left\lfloor\log_3\frac{A}{16J}\right\rfloor .
\]
In terms of the new bit width \(K=4k\), this grows as \(K/(8\log_2 3)+O(1)\). This is an unconditional lower bound on the temporal rank of a specified family. It does not give the much larger upper bound needed to exclude primality.

Indeed \(H_n(Jx)=H_n(x)\) for all \(P\nmid x\). Multiplication by \(J\) exchanges the two halves of the masks, up to multiplication by \(J^2\equiv 2^{1+k/2}\bmod P\) on the returning half. The digit flip cancels on the \(k/2\) returning terms. Consequently on the common domain
\[
 D_n(x)+D_n(Jx)=H_{n+2}(x)+H_{n+2}(Jx).
\]
On the right the intermediate labels with exactly one copy of \(J\) cancel. This is precisely the change \((1+U_J)^2=1+U_{J^2}\) for the commuting substitution operators \(U_a f(x)=f(ax)\). The same statement after taking the tripling difference gives the modified signed-weight read.

Now use the progression in the preceding proof with the odd modulus \(J3^j\) in place of \(3^j\). It is at most \(A/16\) and greater than \(A/48\). Choose \(c\) in that progression with \(J3^j\mid A+c\), and take \(s=(A+c)/(J3^j)\). Both starts \(s,Js\) stay in the agreement interval through time \(j-1\). At time \(j\) the former is still there, while the latter has \(D_n(A+c)=1\). Hence the modified signed-weight word starts with \(j-1\) zeros and a one, proving invertibility. All seed labels are actual positive integers. The same finite Collatz lifts apply. This argument forces an initial **independence** using the carries alone. It leaves room for later dependence.

### A concrete block at Fermat index 33

Here the older index is \(31\). Put \(Q=2^{2^{30}},\ A=Q^2,\ J=1+Q\).
The choices
\[
                  j=677\,455\,661,\qquad s=47
\]
give an **invertible initial Hankel matrix of side \(677\,455\,661\)** for the modified family modulo \(F_{33}\). This statement does not require running that many triplings. The short numerical certificate needed is
\[
                     42\cdot 3^j<Q<43\cdot 3^j.
\]
To reproduce it, start the interval for \(3^0\) at \([1,1]\). Read the bits of \(j\) from the left, squaring and multiplying by three for a one bit, just squaring for a zero bit. At each step round the endpoints outwards to a common binary place keeping 64 leading bits. The final interval for \(3^j\) is
\[
    2^{1073741755}[13847543156468841875,13847543156490335352].
\]
Since \(Q/2^{1073741755}=2^{69}\), the inequalities follow by integer multiplication. Consequently \(A/(J3^j)\) lies between 41 and 43, giving the asserted maximal \(j\). Also \(A<47J3^j<3A/2\) and \(47J3^j-A\equiv5\bmod8\) since \(j\) is odd. Thus the first one occurs at time \(677\,455\,660\). This certifies the beginning of the modified word. It does not evaluate the determinant of the original rank test.

## How much rank can the full recursion remove at a prime?

Use \(n\ge3,\ N=A/(2k)\), and consider at this one modulus both \(M_n\) and its lower half \(M_n^-\), using just the masks with \(F_{n-1}\) absent. Let \(\rho\) denote temporal binary Hankel rank on \(x=3^t\). Put
\[
 \epsilon_n=\sum_{i=0}^{n-2} 2^{-\max(n-i+1,i+2)}.
\]
**PROVED.** At a prime, for one and the same integer \(E\) with \(0<E\le N\epsilon_n\),
\[
                 \rho(M_n^-)=N-E,\qquad
                 \rho(M_n)=N/2-E.                              \tag{4}
\]
At every composite both ranks are strictly below \(N/2\). At \(n=33\) we have \(\epsilon_n<3/2^{18}\), and the bound decreases thereafter. Thus adding the final mask direction costs **exactly half the original rank** at a prime, while all the others together cost less than 12 parts per million for \(n\ge33\). For the full family the sharper discriminator is the minimal period, exactly \(N/2\) at a prime and smaller at a composite.

**Two order bounds.** Write \(H=\langle2\rangle\bmod P,\ J=1+2^{k/2}\). Under primality the quotient by \(H\) is cyclic of order \(N\), with unique involution \(JH\). For \(0\le i\le n-2\) let \(a=2^i,\ R=k/a,\ Y=2^a\), so \(P=Y^R+1\). We claim that the quotient order \(T_i\) of \(1+Y\) satisfies
\[
                         T_i\ge\max(2R,4a).                    \tag{5}
\]
The label is odd, greater than one and below \(A/2\), so it is outside \(H\). At \(s=T_i/2\) we must have \((1+Y)^s\in JH\).

If \(s\le R/2\), the positive integer on the left is at most \(3^{k/2}<(A-2^{k/2})/2\) for \(k\ge8\), since \(1+2^a\le3^a\). The only odd representatives of \(JH\) below this cutoff can be \(2^{k/2}\pm1\). Indeed the class consists of the signed multiples of these two numbers by \(2^r\) for \(0\le r<k/2\). The plus sign is excluded by coprimality of Fermat labels, the minus sign by reduction modulo eight since powers of 3, 5 or 1 modulo eight never give 7. Hence \(s>R/2\), and \(T_i\ge2R\) since it is dyadic.

For \(a\ge4\) suppose \(s\le a\). Reduce \((1+Z)^s\) modulo \(Z^R+1\) with degree below \(R\). Every coefficient has magnitude strictly less than \(Y/2\). Indeed the total of each parity of binomial coefficients is \(2^{s-1}\), and when \(s=a\ge4\) each parity already meets at least two classes modulo \(R\ge4\). Write a member of \(JH\) as
\[
              \pm 2^r Y^b(1+Y^{R/2}),\qquad 0\le r<a .
\]
The corresponding polynomial in \(Z\) has two reduced coefficients of magnitude at most \(Y/2\). The difference polynomial therefore has coefficients of magnitude below \(Y\). Its value at \(Y\) is divisible by \(P\) but at most \(Y^R-1\) in magnitude. It must vanish there, and successive reduction modulo \(Y\) makes every coefficient zero. This is impossible. At \(\exp(\pi i/R)\) and \(\exp(3\pi i/R)\) the right polynomial has the same absolute value, while \((1+Z)^s\) has different absolute values. Thus \(s>a\) and \(T_i\ge4a\). For \(a=1,2\) the first bound already suffices.

At a prime express each label as \(3^{l_i}\) modulo \(H\). The shift polynomial \(\prod(1+U^{l_i})\) on the [full rank parity sequence](fermat-rule90-tripling.md) removes multiplicity
\(\sum 2^{v_2(l_i)}=\sum N/T_i\) at \(U=1\), up to the available rank. For the lower half this gives \(E\le N\epsilon_n\) by (5). Adding \(J\) removes \(N/2\) more. Indeed \(\epsilon_n<1/4\) since its summands are bounded by \(2^{-(n-i+1)}\). The full rank in (4) is therefore strictly between \(N/4\) and \(N/2\). The period is the least power of two at least this rank by the single-root minimal polynomial. The composite bound follows from the common tripling period. At \(n=33\) the largest summand is \(2^{-18}\), halving in either direction, and the summands at \(n+1\) with shifted indices \(i+1\) are bounded by their predecessors. More precisely the new \(i=0\) term is offset by the decrease at the upper end, where the \(i=n-2\) summand halves to \(2^{-n-1}\). In particular \(\epsilon_n=O(k^{-1/2})\) by the same geometric split.

For the one-modulus modification above, now index the **new** width by \(n\ge6\). The label squared is \(F_{n-3}\). The prime rank on any nonzero start is exactly \(N/2-E-N/T_{n-3}\) by the extra copy of that translate factor. It still exceeds \(N/4\) since \(\epsilon_6=13/128\), \(\epsilon_n\) decreases, and \(1/T_{n-3}\le1/32\). At a prime its period is therefore still \(N/2\). At a composite the period is smaller, so the modified family also gives a criterion on its own.

**OPEN.** It would suffice to force even one extra loss beyond the bound \(N\epsilon_n\) on the lower half, or period strictly below \(N/2\) on the full family. The exact first mismatch compares *two different moduli* and supplies neither conclusion. The [phase identities](fermat-earlier-signs.md) determine individual terms \(N/T_i\) for the first few labels and give stronger tests for small families.

## Reproduction

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/fermat_pascal_depth.py) with

    python3 -B 04-computation/experiments/fermat_pascal_depth.py

For \(n=2,3,4\) it checks every old mask at every odd input in both intervals of (1) and finds the first signed-weight disagreements directly at \(7,87,21847\). For \(3\le n\le9\) the short starts selected by the construction are \(29,31,39,47,21,53,29\), with first disagreement times \(1,6,16,36,77,157,319\) respectively. The test uses the original digit XOR for signed weight on both moduli. Binary elimination over a complete period at \(n=3,4\) gives the pairs of ranks \((14,6)\) and \((2042,1018)\) in (4). For the single-modulus modification it checks every bit through the forced one at indices 6 through 11, obtaining block sides \(2,7,17,37,78,158\). At index 33 it checks only the small integer certificate above.
