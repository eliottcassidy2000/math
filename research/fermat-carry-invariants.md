# How large a Boolean invariant the Fermat carry rule needs

**PROVED.** There is no nonconstant Boolean polynomial of bounded degree invariant under the true [Rule 90 evolution with carries](fermat-rule90-tripling.md) at arbitrarily large widths. Any nonconstant invariant over the binary field, even one allowed to distinguish the two signs, must use a monomial of degree at least
\[
                         1+\left\lfloor\log_{11}((2k+1)/3)\right\rfloor .
\]
Here \(k=2^n\), so the bound is ten at \(n=33\) before tensoring. The tensor argument below raises this to **twenty** there and gives degree \(\gg k^{\log_{16}(4/3)}\) uniformly. Its interactions must occur on many different scales. The argument uses the nonlinear carries on carefully separated blocks, with no hypothesis about factors of the tested number. The existence of a suitable invariant **of growing degree** for every \(n\ge33\) remains **OPEN**.

## Exactly what kind of invariant would suffice

Write \(k=2^n,\ P=2^k+1,\ n\ge3\). Read the \(k\) bits of \(x=r-1\), \(1\le r<P\), in order of increasing significance. This reverses the display order in [the tripling note](fermat-rule90-tripling.md). Write \(T\) for tripling \(r\) modulo \(P\), thus
\[
                  T(x)=(3x+2)\bmod P .
\]
Its values lie in \([0,2^k)\) since \(3\) is invertible. Doubling \(r\) is cyclic rotation of the \(k\) bits with a flip at the seam, and negating \(r\) complements them all. Both commute with \(T\). The odd word \(E\) of adjacent differences, with a flip at the seam, is an affine map of the bits of \(x\) with exactly two preimages per value. Substituting this map cannot increase algebraic degree.

The following are equivalent.

* The signed-weight parity sequence from \(r=1\) has Hankel rank strictly below \(N=2^{k-n-1}\).
* Some nonconstant Boolean function of all \(k\) bits satisfies \(f(Tx)=f(x)\) for every input.
* There is such a function of the odd state \(E\) alone, invariant also under rotations.

Indeed the [rank criterion](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times) gives the first condition exactly at composite \(P\). At a prime, \(3\) generates all nonzero residues, leaving no nonconstant invariant. At a composite the nonunit indicator is a nonconstant example factoring through rotation classes. Invoking this example to prove compositeness would be circular unless nonconstancy can be established independently. The degree bound below also applies to **any** nonconstant invariant of the first kind when no rotation or sign constraints are imposed on it.

## A strict loss of packing at every scale

Use the unique multilinear polynomial of \(f\) over \(\mathbb F_2\). For each positive integer \(R\), let \(m(R)\) be the largest number of mutually cyclically \(R\)-separated coordinates occurring together in a nonzero monomial. Separation means distance at least \(R\) on the circle of \(k\) sites. A singleton is separated for every \(R\). In particular \(m(1)=\deg f\). For any nonconstant invariant,
\[
             \boxed{m(R)>m(11R+5)\qquad (11R+5\le k).}              \tag{1}
\]
Starting at \(R=1\), the \(j\)-th iterate of \(R\mapsto11R+5\) is \((3\cdot11^j-1)/2\). This gives the stated degree bound. The strict inequalities also rule out sums of arbitrary tests on bounded consecutive windows. For example \(m(\lfloor(k-5)/11\rfloor)\ge2\) for \(k\ge16\).

### Local functions on one interval

We use two elementary facts. A Boolean function on an interval of bits is called local here if no monomial contains two sites at distance at least \(R\) in the ordinary interval metric, and its value at zero is zero. It is additive on disjoint packets separated by at least \(R\), even when each packet has many bits. Set
\[
 B=3^a,\qquad a=\min\{j:3^j\ge 2^R\},\qquad
 \ell=\lfloor\log_2 B\rfloor,\quad c=\ell+1.
\]
Then \(R\le\ell\le R+1\) and \(B\equiv1,3\bmod8\). Around a site \(z\) put
\[
 I=[z-2R-\ell-c,z+2R+\ell+c-2],\quad
 I'=[z-R-\ell-1,z+R+\ell-1],\quad J=[z-R+1,z+R-1].
\]
The first and last \(c\) bits of \(I\) are at distance at least \(R\) from \(I'\), and \(I'\) contains \(J\). All intervals in this argument use integer coordinates. An input in an interval is a nonnegative integer with all its set bits there, retaining absolute place values.

**Fact 1.** If a local function \(H\) on \(I\) vanishes on multiples of \(B\), it vanishes on all inputs in \(J\).

Take the first and last \(c\) sites of \(I\) and the middle packet \(I'\). They are mutually separated by at least \(R\). Each packet can represent every residue modulo \(B\) since \(2^c>B\) and 2 is invertible. The value on any one packet depends only on its residue, by completing to zero modulo \(B\) in another packet and using additivity. Write these three residue functions as \(L,C,D\). Then
\[
          L(u)+C(v)+D(-u-v)=0.
\]
Setting \(u=0\) and \(v=0\) in turn shows \(L=C\) and \(D(-u)=L(u)\). Thus \(L\) is additive, hence zero since \(B\) is odd. This proves Fact 1.

**Fact 2.** Suppose \(F,G\) are local functions on \(I\) with
\[
            F(y)=G(y/B)\quad (B\mid y,\ y\text{ in }I).          \tag{2}
\]
Then \(F\) vanishes on \(J\). Dividing an input by an odd divisor preserves its bottom set bit and cannot raise the top set bit, so the right side is defined.

First \(F\) is linear on \(I'\). Indeed take disjoint packets \(u,v\) there with every set bit of \(u\) below every set bit of \(v\). Add a correction to \(u\) on the first \(c\) sites of \(I\) to make it divisible by \(B\), and a correction to \(v\) on the last \(c\) sites for the same reason. Call the results \(u',v'\). The corrections are separated by at least \(R\) from the original packets and one another. Division by \(B\) lowers the highest bit of \(u'\) by at least \(\ell\), and preserves the lowest bit of \(v'\). Thus \(G\) is additive on \(u'/B,v'/B\). Using (2) three times and cancelling the corrections by locality of \(F\) gives \(F(u+v)=F(u)+F(v)\). Splitting into individual bits proves linearity.

To show that the middle coefficients vanish take \(h\in J,\ j=h-2\). Set
\[
             s=2^{j-\ell},\qquad t=2^j\ \text{or}\ 3\cdot2^j .
\]
These inputs are separated by \(\ell\ge R\). The products \(Bs,Bt,B(s+t)\) are all in the linear part, since their possible bit indices lie between \(j-\ell\) and \(j+\ell+2\), using \((3+2^{-\ell})B<2^{\ell+3}\). Hence
\[
                   F(Bs)+F(Bt)+F(B(s+t))=0.
\]
The highest bit of \(Bs\) overlaps just the lowest bit of \(Bt\). In some order \(B,3B\) are 1 and 3 modulo eight. For one choice of \(t\), adding the two numbers changes their bitwise XOR in positions \(j,j+1\). For the other it changes it in positions \(j,j+1,j+2\). Subtract the two linear equations to get \(F(2^h)=0\). This proves Fact 2. The second carry is essential for removing the remaining parity possibility.

### The simultaneous interaction

Suppose \(m(R)=m(11R+5)=m\). Choose \(m\) sites at mutual cyclic distances at least \(11R+5\) in one monomial. Extend that monomial to an inclusion-maximal monomial of \(f\). Every site of this monomial is within distance \(R-1\) of one of the chosen sites, since another separated site is forbidden.

Place the seam in a gap of length at least \(11R+5\), using the entire circle when \(m=1\). Formally precompose \(f\) with a power of the signed rotation from doubling. This preserves invariance under \(T\) and the packing numbers. It carries inclusion-maximal monomials to their rotations, since complementing any coordinates introduces only submonomials. Use intervals \(I_i,J_i\) about the chosen sites \(z_i\) as above. Each \(I_i\) has length \(4R+4\ell+1\). The combined length of this interval, the lowest \(c\) bits, and two empty stretches of \(R-1\) bits is
\[
             (4R+4\ell+1)+c+2(R-1)=6R+5\ell\le11R+5 .
\]
So the seam can be placed with the \(I_i\) separated by at least \(R\) from one another and from the lowest \(c\) bits.

For inputs \(y_i\) on \(I_i\) consider
\[
       A(y_1,\ldots,y_m)=
       \bigoplus_{D\subseteq\{1,\ldots,m\}} f\Big(\sum_{i\in D}y_i\Big).
\]
It retains exactly the monomials on these intervals touching all \(m\) intervals. In particular the chosen maximal monomial survives on the smaller \(J_i\). Fixing any other arguments, \(A\) is local on each \(I_i\). Two sites there at distance at least \(R\) and one from each other interval would contradict \(m(R)=m\). Within each \(I_i\) an ordinary separation of at least \(R\) is also a cyclic separation of at least \(R\), since \(k\ge11R+5\).

For all \(y_i\) individually divisible by \(B\), apply \(T^a\) to every term on the divided inputs. This gives
\[
                     A(\mathbf y/B)=A(\mathbf y).
\]
In fact \(T^a(x)=Bx+B-1\bmod P\). Here the constant \(B-1\) lies below all the packets with no overlap or wrap. Terms involving this additional packet and all \(m\) other packets are forbidden by \(m(R)=m\), so it has no effect on the mixed sum.

Apply Fact 2 in the first interval with all other arguments divisible by \(B\), taking \(F\) with the undivided others and \(G\) with divided others. This gives zero whenever the first input lies in \(J_1\). Now apply Fact 1 successively to each remaining interval to allow arbitrary arguments on its smaller \(J_i\). We obtain zero on all the \(J_i\) together, contradicting the retained monomial. This proves (1).

## A tensor product raises the degree bound to a power of the width

**PROVED.** Allowing some intervals to have nonlocal interactions gives
\[
       \boxed{m(R)\ \ge\ \tfrac43\,m(16R+8)\quad(16R+8\le k).}   \tag{3}
\]
Together with the two carry tests in Fact 2 this yields
\[
       \deg f\ \gg\ k^{\log_{16}(4/3)}=2^{\,n\log_{16}(4/3)} ,
       \qquad \log_{16}(4/3)>0.103.
\]
For \(k=2^{33}\), iterate (3) on the successive radii
\(1,24,392,6280,100488,1607816,25725064,411601032,6585616520\).
Rounding up at each step from the largest radius gives
\(1,2,3,4,6,8,11,15,20\), hence degree at least **20**.
This is a lower bound on the complexity of an exact invariant. It does not show one exists.

### Splitting a test between the input and the output

Keep \(B,\ell,c\) from Fact 2. Around \(z\) retain \(J\) and enlarge \(I\) to
\[
       I_*=[z-L,z+U],\quad L=2R+2\ell+1,\quad U=2R+3\ell .
\]
Use the finite input set \(X=\{x:Bx\text{ is supported in }I_*\}\). Such an \(x\) is itself supported there. This set contains all inputs supported on \(J\). Consider two subspaces of functions on \(X\) over the binary field.
\[
 \mathcal V=\{x\mapsto G(x)\},\qquad
 \mathcal W=\{x\mapsto F(Bx)\},
\]
where \(F,G\) are local on \(I_*\), now **allowing constants**. For a fixed \(u\) supported on \(J\), the functional \(D_u(H)=H(u)+H(0)\) vanishes on \(\mathcal V\cap\mathcal W\). Indeed subtract the common value at zero and apply Fact 2 on all translates of \(I\) with centers \(z,z+1,\ldots,z+\ell+1\), setting all other input and output bits to zero. Division stays in the translated interval. This makes \(F\) zero on each of the corresponding translates of \(J\). Hence \(F\) vanishes on all inputs supported on their union \([z-R+1,z+R+\ell]\). Every monomial there of diameter below \(R\) fits one of the translates, and no other monomials are allowed. The product \(Bu\) fits that union.

By finite-dimensional duality there is a decomposition
\[
                  D_u=P_u+Q_u,\qquad
              P_u|_{\mathcal V}=Q_u|_{\mathcal W}=0 .             \tag{4}
\]
For example, on \(\mathcal V+\mathcal W\) define \(P_u(v+w)=D_u(w)\), which is well defined by the intersection condition, then extend linearly. Both functionals annihilate constants. They need not be single evaluations.

### Counting the separated exterior pieces

Put \(M=m(16R+8)\), \(m=m(R)\), \(d=m-M\), and suppose \(m<4M/3\).
In an inclusion-maximal monomial with support \(A\) realizing \(M\), fix \(M\) such separated sites. Extend them to a maximal \(R\)-separated subset \(C\) of \(A\), adding at most \(d\) sites. Every point of \(A\) lies within \(R-1\) of \(C\).

Set aside any original site at distance less than \(8R+4\) from an added one. An added site can put aside at most one original. Write \(b\le d\) for the number set aside and \(s=M-b>0\) for the number retained.
At each retained site \(z_i\), any member of \(A\) outside the central packet \(J_i\) is at distance at least \(7R+5\) from \(z_i\), by the covering just proved. Use \(I_{*,i}\) about these \(s\) sites. Their lengths are \(4R+5\ell+2\le9R+7\). They are mutually separated by at least \(R\), and two sites within any one of them separated by \(R\) in the interval metric are still separated by \(R\) cyclically.

Choose the seam immediately after the right end of one of the larger intervals, using signed rotation as before. Partition the exterior sites \(A\setminus\bigcup_i J_i\) into packets by cutting at each gap of size at least \(R+c\) in the resulting linear order. Suppose \(b-t\) distinct packets contain the \(b\) sites set aside. Then
\[
                              d\ge b+2t.                        \tag{5}
\]
Indeed there are \(t\) pairs of consecutive original sites joined in a single exterior packet. No retained site can lie between them because its surrounding empty space in the exterior is wider than the permitted gaps. Between two such joined sites, successive members of \(C\) are at distance at most
\[
                     2(R-1)+(R+c-1)\le4R-1 .
\]
Otherwise a gap in the exterior would be at least \(R+c\), since every exterior site is within \(R-1\) of some member of \(C\). The original separation is at least \(16R+8\), so each joined pair needs at least four added sites strictly between its endpoints. The \(t\) open intervals are disjoint. At least \(b-2t\) originals set aside belong to none of the pairs. Their distinct nearby added sites are outside all those open intervals, by the original separation. This proves (5).

### The tensor cancellation

Allow arbitrary inputs \(x_i\in X_i\) for the retained intervals. In each exterior packet \(j\), choose an arbitrary word \(e_j\) supported on its sites. We have
\[
             U+c+R=3R+4\ell+1\le7R+5,\qquad L\le U .
\]
Thus the first \(c\) bits are empty. The exterior packets are separated by at least \(R+c\) from one another and from all \(I_{*,i}\). Multiplication by \(B\) raises the highest bit of a packet by at most \(c\) positions and preserves its lowest one, leaving at least \(R\) separation. No exterior packet can cross the cut, since a retained interval ends there. The products \(Bx_i\) already fit their intervals. Consequently there is no wrap or overlap in
\[
 f\Big(\sum_j e_j+\sum_i x_i\Big)
       = f\Big(B-1+\sum_j Be_j+\sum_i Bx_i\Big),                  \tag{6}
\]
which is the identity from \(T^a\). All the variable packets remain separated by at least \(R\) cyclically, including across the seam.

For each retained interval choose any \(u_i\) supported on \(J_i\) and use the functional \(D_{u_i}\) on \(x_i\). For each exterior packet choose any \(v_j\) supported there and take the difference of evaluations at \(e_j=0,v_j\). Apply the tensor product of all these functionals to the common function in (6). Expand (4) on the retained intervals only. In each term there are at least \(s/2\) factors of type \(P\), or at least \(s/2\) factors of type \(Q\).

In the first case evaluate on the left of (6). A surviving monomial must touch every retained interval and every exterior packet, since all factors kill constants. In every interval with a \(P\) factor it must have two sites at distance at least \(R\), since \(P\) annihilates local input tests. In the second case use the right side. A monomial factors across the disjoint supports of the separate variables \(Bx_i,Be_j\) and the constant \(B-1\). The same bound follows from the \(Q\) factors killing local output tests. In either case the number of mutually \(R\)-separated sites in a surviving monomial must be at least
\[
             3s/2+b-t=3M/2-(b+2t)/2
                    \ge 3M/2-d/2 > m ,
\]
by (5) and \(m<4M/3\). This is impossible.

Thus the full mixed difference vanishes on all these assignments. On the left side it is precisely the polynomial obtained by keeping terms touching every central packet and every exterior packet, with all coordinates outside their union set to zero. The original monomial on \(A\) survives, a contradiction. This proves (3). Iteration starting at radius one uses radii \((23\cdot16^j-8)/15\), giving the power bound.

## An exact one-bit locality obstruction

Independently of degree, every nonconstant invariant must depend on **every** bit of \(x\). Otherwise rotate the omitted site to the least significant bit. Then the value on \(x=2j,2j+1\) is a common \(h(j)\). Write \(P=6A+5\), so \(0\le j\le3A+1\). For \(0\le j<A\), the input pair at \(j\) gives
\[
           h(j)=h(3j+1)=h(3j+2).
\]
The input pair at \(j+A+1\) wraps once and gives \(h(3j+1)=h(3j+3)\). Thus every triple following the initial index has the value of its earlier parent. The pair at \(j=A\) gives \(h(3A+1)=h(0)\). All values coincide. In particular no \(T\)-invariant observer of \(k-2\) consecutive sites of \(E\) can be nonconstant.

## Where the odd total goes at a composite

The previous bounds concern invariants. There is a different hazard with summing the original rank observable over all initial states. On the odd words let \(S\) denote rotation and let \(p(E)\) be signed-weight parity. Take \(h(E)\) to be the parity of the bits of \(x\), well-defined after sign identification since \(k\) is even. By the [tripling weight formula](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue),
\[
                p=h+h\circ T,\qquad h(SE)=h(E)+1 .
\]
Thus on a cycle of the induced tripling on rotation classes, the XOR of \(p\) is the parity of the rotation at return.

Partition rotation classes by additive order \(d=P/\gcd(P,r)>1\). The XOR over this entire stratum is one **exactly** for \(d=l^a\) with \(l\) prime and \(l\equiv5\bmod12\). Indeed the stratum is the group of units modulo \(d\) divided by \(H=\langle2\rangle\) of order \(2k\). Every cycle has length \(m=\operatorname{ord}_d(3)/|\langle3\rangle\cap H|\). Its rotation parity is odd exactly when \(H\subseteq\langle3\rangle\). In this case there are \(\varphi(d)/\operatorname{ord}_d(3)\) cycles. This number is odd precisely when the order of 3 has the full 2-part of \(\varphi(d)\). With two distinct primes dividing \(d\) this is impossible by the Chinese remainder theorem. At a prime power it is equivalent to 3 being a nonsquare modulo \(l\), since lifting adds only odd factors. In that case the cyclic unit group also ensures containment of \(H\). All the primes here are 1 modulo four, so the nonsquare condition is \(l\equiv5\bmod12\).

The total XOR is always one by the Jacobi symbol \((3/P)=-1\). At a composite \(P\) it lies entirely on nonunit strata, since \(P\) is never a proper prime power. For the latter fact an odd exponent \(a>1\) in \(P=l^a\) would give a nontrivial odd divisor of \(P-1\) by the geometric sum, and even \(a\) would give an odd square one above \(2^k\), strictly between consecutive squares. Thus the same global parity can coexist with either rank outcome.

## Reproduction

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_carry_invariants.py`. The [checker](../04-computation/experiments/fermat_carry_invariants.py) tests the 16,384 pairs of carry comparisons for every site of the inner packet at radii 1 through 128. At radii one and two, binary elimination with all 9 and 41 local monomials respectively forces the inner packet evaluations in both Facts from just the first 11 and 768 positive multiples. For the tensor step it constructs the dual splittings (4) by elimination on 23 and 5,633 allowed inputs respectively, including zero. It independently takes the XORs over all rotation classes for additive orders 17, 257 and 65,537 at their Fermat widths, and the two proper nontrivial orders at width 32. The 10 classes at order 641 give one and the 104,694 classes at order 6,700,417 give zero. It does not enumerate the unit stratum of the composite or decide any unknown Fermat number.

