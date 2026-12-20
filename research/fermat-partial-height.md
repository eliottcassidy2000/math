# One known prime selects a height minor

**PROVED.** For the [height pairing anchored at 3](fermat-height-pairing.md) a single known prime occurring once can sometimes determine a binary minor without knowing the remaining prime factors or even their multiplicities. Write \(P=F_n=2^k+1\), \(k=2^n,\ n\ge3\), and
\[
     d=\deg B(3,3),\qquad D(s,t)=[Y^{2d}]\Delta(s,t).
\]
For any \(p\parallel P\) prime, choose \(s=1+c(P/p)\) nonsquare modulo \(p\), and put \(b=\eta_p(3)\). For every unit \(t\),
\[
       \boxed{\ (-1)^{D(s t^b,t)}=
                 \left(\frac{t}{p}\right)\left(\frac{t}{P}\right)^b.\ }
\]
The two cases read the Legendre character at \(p\) and the Jacobi character at \(P/p\), respectively. The selected row can be very large.

Indeed let \(M=\prod_{q^e\parallel P}q^{\lfloor e/2\rfloor}\), over full prime powers. In the [height formula](fermat-height-pairing.md#the-measured-entries) each \(W_q\) has degree at most \(4M\), with equality exactly when \(e\) is odd. The Jacobi sign of 3 therefore gives \(d=4M\). Restrict \(\eta\) and \(\lambda=\eta(3)\) to the odd-exponent primes. Then
\[
    D(x,y)=\eta(x)\cdot\eta(y)+
                   (\eta(x)\cdot\lambda)(\eta(y)\cdot\lambda).
\]
The choice of \(s\) gives \(\eta(s)=e_p\), possible since \(P/p\) is invertible modulo \(p\). In \(D(s,t)+b D(t,t)\) the unknown terms involving \(\lambda\cdot\eta(t)\) cancel. What remains is \(\eta_p(t)+b\sum_q\eta_q(t)\), proving the formula. This projection can discard even-exponent coordinates. The full polynomial retains them.

In particular \(J=1+2^{k/2}\) has Jacobi sign one modulo \(P\), so
\[
       D(sJ^b,J)=[v_2(p-1)=n+2].
\]
Here \(J\) has order \(4k\) locally, as in the [squarefree calculation](fermat-height-labels.md#two-different-restrictions-of-the-anchored-form). When this bit is one, \(t\mapsto D(sJ^b,t)\) on units, extended by zero, is a doubling- and tripling-invariant detector. It flips between each original carry mark and its \(J\)-translate, giving odd pairing.

## A complete graph at the twelfth index

**FINITE-EXACT.** Take \(P=F_{12}\), \(p=114689\), and the other five primes \(q_i\) in the checker in increasing order, beginning with \(26017793\). On all six, 3 is a nonsquare and each occurs once. Set
\[
       s_i=1+c_i\frac{P}{p q_i},\qquad (c_i)=(1,2,5,2,1).
\]
Each \(s_i\) is a nonsquare at just \(p,q_i\). Thus \(B(s_i,3)=0\) and
\[
       \Delta(s_i,t)=Y^d B(3,3)(\eta_p(t)+\eta_{q_i}(t)).
\]
At \(s_1\) the three inputs \(t=5,23,J\) all give a nonzero minor. On the five selected labels the normalized matrix is exactly the adjacency matrix of \(K_5\). Two distinct supports share the one coordinate \(p\), while a support paired with itself has even size. Its binary rank is four because its kernel is the constant line. This is the rank of the restriction only.

## A two-label displacement test

**FINITE-EXACT.** The [FermatSearch registry](https://www.fermatsearch.org/factors/faclist.php) supplies 38 candidate divisors for 19 indices in \(12\le n\le32\), excluding 20 and 24. For this input list the **unique** pair of distinct primes at most 31 covering all 19 indices by the boxed formula is \(17,23\). Coverage means that for each index some listed \(p\) and one of these two displacements give a negative right side. The checker can take \(t=17\) except at \(26,27,28,32\), where it takes 23. In every case \(1\le c\le10\) suffices. The row is allowed to depend on the prime, the index and the displacement. The separate \(J\)-test succeeds at
\[
       12,14,15,17,18,19,21,22,23,25,27,29,30,31,32 .
\]

Run `python3 -B 04-computation/experiments/fermat_partial_height.py` with PARI/GP available as `gp`. The [checker](../04-computation/experiments/fermat_partial_height.py) constructs and verifies primality certificates, checks exact divisibility by reducing modulo \(p^2\), and exhausts displacement pairs from the primes through 31. It computes the Jacobi sign of an odd prime displacement \(t\) by reciprocity from \(P\bmod t\). No full integer beyond \(F_{12}\) is constructed. Neither the finite coverage nor the formula supplies a prime divisor at an unknown index.
