# Eight tilings, Catalan's unit gap, and actual feeder-twist signs

Extends [integer quadratic feeders](../quadratic_integer_feeders_goldfeld_twists_20261204/README.md) and the distinction [between primitive Euler factors and exact targets](../euler_three_triangle_channels_20261204/README.md).

## 1. The binary exception is Catalan's adjacent-power exception

The two-cycle of \(x^2-n\), at \(n=k(k-1)+1,\ k\ge2\), is \(-k\leftrightarrow k-1\). Its multiplier is \(-M\), where \(M=4k(k-1)\) and
\[
M+1=(2k-1)^2.
\]
Consequently by Mihăilescu, \(M\) is a nontrivial perfect power iff \(k=2\): \(8=2^3,\ 9=3^2\). The elementary special case for powers of 2 follows because coprime consecutive powers of 2 must be 1 and 2. Later \(k=3,4\) give \(24+1=5^2,48+1=7^2\); the small primes \(2,3,5,7\) play these precise roles, not a cutoff governing all future primes. The two-cycle multiplier, next square, and feeder twist are different integers: at \(k=2\) they are 8,9,10, with 10 from feeder radicands 5 and 2.

## 2. Actual operators on the eight four-vertex tilings

Fix spine \(0\to1\to2\to3\); chords \(02,03,13\) form \(V=\mathbb F_2^3\). Index the rows and columns of a binary \(8\times8\) board by these same tilings. Translation matrices \(P_a(x,y)=1_{y=x+a}\) satisfy \(P_aP_b=P_{a+b}\). Every simultaneously translation-invariant board is \(\sum_a f(a)P_a\), since entries depend only on \(y-x\); composition is group convolution, diagonalized over the reals by the eight Walsh characters. This is not the different use of an \(8\times8\) board as a pair of nine-vertex tilings.

With \(D_i=I+P_{e_i}\), the three independent optional chord flips give \(D_1D_2D_3=J_8\), with widths 1,2,4,8 and exactly one route to each endpoint. If you reuse a direction instead, \(D_i^2=2D_i\) over the integers, zero over \(\mathbb F_2\); the support does not widen. More generally \((\sum f(a)P_a)^2=(\sum f(a))I\) over \(\mathbb F_2\). Thus composition, swapping directions, and repeating a direction distinguish integer counts from support and parity. The axis involution exchanges chord bits 02 and 13 and fixes 03, so its four blue states are the fixed plane \(x_{02}=x_{13}\). The three local quadratic signs of \(A,B,AB\) also give a four-state plane, \(b_{AB}=b_A+b_B\), stable under swapping A and B. A linear coordinate change identifies these planes; it does not identify the product sign with the global elliptic root number.

## 3. Direct census of actual signs

Write \(F_1=(k-2)(k-1)k(k+1)\), \(F_2=(k^2+1)((k-1)^2+1)\) and \(F_i=d s^2\), \(d\) squarefree. Use base curves \(E_1=[0,-1,0,-4,4]\) of conductor 24 and \(E_2=[0,3,0,-4,-12]\) of conductor 40. The second equation is the Jacobian of the second feeder quartic, not a curve inferred just from a common value of \(j\). Checked with PARI/GP 2.17.2 ellfromeqn; coredisc(d), not d, is the integer discriminant argument to elltwist.

Scanned \(3\le k\le200000\) for the fixed rail, \(2\le k\le200000\) for two-cycle. Used direct ellrootno for every value, then verified every sign against the local formulas below.

| Rail | Negative occurrences in k order | Distinct computed twists | Negative among first 10,000 increasing d in sample | Negative among computed d≤10^14 |
|---|---:|---:|---:|---:|
| fixed | 138896 / 199998 | 199997 | 6355 | 11681 / 18479 |
| two-cycle | 183999 / 199999 | 199999 | 8579 | 4805 / 5618 |

The duplicate fixed-rail \(d=39270\) occurred at \(k=35,1682\). No duplicates in the sampled two-cycle rail. These d-ordered samples are not certified exhaustive under their displayed height bounds: a later k can have an exceptionally large square divisor.

## 4. Local sign calculation and proved k densities

At an odd good prime dividing the squarefree twist parameter, the new local sign is \((-1/p)\), and otherwise it is +1. At infinity it is −1. Write \(v=v_p(F_i), u=F_i/p^v\). Quadratic twists locally depend only on the local squareclass; for verification the eight \(2\)-adic representatives are \(1,3,5,7,2,6,10,14\). The local root numbers at 2 on these representatives are:
\[
E_1:(-,+,+,+,+,-,+,-),\qquad E_2:(+,+,-,+,+,-,+,-).
\]
At 3 on \(E_1\), the signs at \(1,2,3,6\) are \(+,-,-,-\). At 5 on \(E_2\), the signs at \(1,2,5,10\) are \(-,+,+,+\).
These finite tables are obtained by exact local ellrootno, independently used to recover the direct global census.

For the fixed rail, \(W_1=-H_2H_3\). Here \(H_2=W_2(-1/u)\) at 2, and \(H_3\) is +1 if \(v_3\) is odd, otherwise \((u/3)\). This absorbs all the good odd-prime signs into the odd unit mod 4, with the factor at 3 adjusted. Exactly one of the four consecutive factors has valuation \(j\ge2\) at 2, one other has valuation 1. Conditional on j, the mean of \(H_2\) is 1 for j even and −1/2 for j odd (enumerate which factor is divisible by 4 and the four odd unit classes mod8). The probabilities of j are \(2^{1-j}\). Thus \(\mathbb EH_2=1/2\). Modulo 9 the classes without a factor divisible by 9 contribute \(5/9\) to \(\mathbb EH_3\). Of the four remaining classes, two have total valuation starting at 2 and two at 3, with geometric further valuation. At even valuation the unit character balances; odd valuation gives +. These contribute \(2/9\). CRT and summable tails give \(\mathbb EH_3=7/9\) independently of \(H_2\). Hence the negative density is \(25/36\).

For the two-cycle rail, \(F_2=n^2+1\) with n odd; \(v_2(F_2)=1\), \(F_2/2\equiv1,5\bmod8\). The sign at 2 is +1 in both cases. All other odd prime factors of \(F_2\) are 1 mod 4. Therefore \(W_2=-1\) if \(v_5\) is odd, and is \((u/5)\) if \(v_5\) is even. Modulo 25 the 21 shallow classes contribute \(-19/25\) to the sign mean; the four deep classes \(7,8,18,19\) have total valuation starting at 2,3,3,2. Their contribution is \(-2/25\), with the even-valuation unit characters balancing. Thus the sign mean is \(-21/25\) and negative density \(23/25\). In both rails, approximating local data by residue classes incurs a tail tending to zero (the quartic factors have only finitely many distinct simple p-adic roots at the relevant primes).

## 5. An exact controlled d-order limit

Do not assume that sorting by d should retain the k-order percentages. For each fixed square part s, the cutoff \(d\le X\) is \(k\le X^{1/4}\sqrt{s}+O(1)\) since \(F_i(k)=k^4+O(k^3)\). For fixed s the class with exactly that square part and a given sign has a density given by its local factors. For the fixed rail the large-prime-square sieve error is elementary for linear factors. For the two-cycle rail use the large-square-divisor estimate for \(x^2+1\) (Estermann or Heath-Brown), on each factor; outside 2 and 5, the two factors have no common prime, so this bounds their union as well. For example in the usual small/large divisor proof, union-bound \(Y<p\le K^{1/3}\) by the roots mod \(p^2\); the count of larger square divisors \(p^2\mid x^2+1\) is \(o(K)\) by the large-divisor estimate. Then let Y increase. High valuations at a fixed prime contribute a vanishing tail. This justifies the local density product for every fixed s.

When restricting to \(s\le S\), deduplication loses only finitely many k: if \(F_i(k)=(t(k))^2\pm1\) and \(F_i(k_j)=d s_j^2\), then
\((s_2 t(k_1)-s_1 t(k_2))(s_2 t(k_1)+s_1 t(k_2))=\pm(s_1^2-s_2^2)\).
For fixed unequal positive s this has finitely many solutions; equal s gives the same k by monotonicity. The sign cannot depend on which representative realizes a common d. Consequently taking \(X\to\infty\) at fixed S, then \(S\to\infty\), gives a true d-height statistic for the truncations. Weight the local valuation v at p by \(p^{\lfloor v/2\rfloor/2}\) (the local factor of \(\sqrt s\)) and normalize. The Euler products converge since the correction at good p is \(O(p^{-3/2})\), and all good-prime factors cancel in the sign ratio.

The resulting normalized local means are \(0.3786796565\) for \(H_2\), \(0.6790783545\) for \(H_3\), and \(-0.7106638146\) for the two-cycle sign factor at 5. Thus the double-limit negative percentages are **62.8577% fixed, 85.5332% two-cycle**. To reproduce, weight each shallow class in the previous section by \(p^{\lfloor v/2\rfloor/2}\); on a deep class starting at \(v_0\), use \(v=v_0+j\) weighted by \((1-1/p)p^{-j}p^{\lfloor v/2\rfloor/2}\). At 2 use j from the previous section and actual F valuation j+1. These are geometric sums in even and odd j.

This does not commute the limits \(S\to\infty\) and \(X\to\infty\). To settle the unrestricted d-ordered density by this route needs a uniform bound on the number of *distinct* small squarefree d accessible only through large square parts. Neither the direct census nor the local sieve in k establishes it. Root number −1 forces odd analytic rank; neither sign proves exact rank. The full family of twists is a different ordering and ensemble.

### Replay (PARI/GP)

    E1=ellinit([0,-1,0,-4,4]); E2=ellinit([0,3,0,-4,-12]);
    print(ellfromeqn(y^2-(x^2+1)*((x-1)^2+1)));
    w(E,d,p)=ellrootno(ellinit(elltwist(E,coredisc(d))),p);
    for(i=1,8,d=[1,3,5,7,2,6,10,14][i];print(d," ",w(E1,d,2)," ",w(E2,d,2)));
    for(i=1,4,d=[1,2,3,6][i];print(d," ",w(E1,d,3)));
    for(i=1,4,d=[1,2,5,10][i];print(d," ",w(E2,d,5)));
    for(k=3,200000,d=core(core(k-2)*core(k-1)*core(k)*core(k+1)); write("fixed.csv",k,",",d,",",ellrootno(ellinit(elltwist(E1,coredisc(d))))));
    for(k=2,200000,d=core(core(k^2+1)*core((k-1)^2+1)); write("two.csv",k,",",d,",",ellrootno(ellinit(elltwist(E2,coredisc(d))))));

[P. Mihăilescu on consecutive powers](https://www.math.kth.se/4ecm/program/mihailescu.pdf) · [PARI elliptic functions](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html) · [Local twist signs](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1112.pdf) · [Heath-Brown on square-free values of n²+1](https://arxiv.org/abs/1010.6217).
