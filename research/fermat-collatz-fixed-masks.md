# A single mask on the displacement of the branch from 27

**PROVED with a finite sieve bound.** Put \(n\ge33,\ k=2^n,\ Q=2^k,\ P=Q+1\).
Take the [fixed-square count](fermat-fixed-square-counts.md)
\[
 H(x)=\#\{1\le y\le Q/2:y^2=x\bmod P\},\qquad
 N_s=\sum_{x^2=x,\ x\ne0}H(sx).
\]
Use this definition **also for nonunits**. The count of solutions
to \(y^4=sy^2\) with \(y^2\ne0\) need not agree there.

Let \(l\) be largest with \(2^l+l\le2n+4\), \(m=2^{n-l}\),
\(b=n-l+1\) and \(W=2^b-1\). Define
\[
 D=7m/4,\qquad E=4k\operatorname{lcm}(1,\ldots,D),\qquad
 z_i=28\cdot2^{E-i}3^i-1\quad(0\le i\le E).
\]
This is a positive odd path with \(3z_i+1=2z_{i+1}\).
It starts at \(27\bmod P\) since \(2k\mid E\), and runs for
\(E\) steps with exactly one two removed per step. Its integer
start is much larger than 27. Set \(s=(z_E-z_0)^2\bmod P\).
Then
\[
 \boxed{\quad P\text{ prime}
 \iff N_s\equiv1\pmod{2^b}
 \iff \binom{N_s+W-1}{W}\equiv1\bmod2 .\quad}                  \tag{1}
\]
The binomial test also rejects \(N_s=0\).
More precisely, at any **composite** matching \(N_1\equiv1\bmod2^b\),
the displaced count satisfies \(N_s\equiv0\bmod 2^{n+1}\).
At \(n=33\), \(b=28,\ D=234881024\). This shifts the arithmetic
to a common displacement and a single count. It still requires
a large exponent and an enormous set of sites.

## The digit where a zero coordinate enters

**PROVED.** For every residue \(v\) let
\(r=\omega(P)\) and \(z=\#\{p^e\Vert P:p^e\mid v^2\}\).
Then
\[
 \boxed{\quad N_{v^2}\equiv 2^z(3^{r-z}-1)/2\pmod {2^{n+1}}.\quad}      \tag{2}
\]
Indeed write \(M_p=p^{\lfloor e/2\rfloor}\) and \(M=\prod M_p\).
At the \(p^e\) coordinate of an idempotent, the choice zero has
\(M_p\) square roots. Choice one has \(R_p=M_p\) roots if the
coordinate of \(v^2\) is zero, and \(R_p=2p^{v_p(v)}\) otherwise,
by the [local count](fermat-half-square-kernel.md#three-reads-for-one-vector).
Thus
\[
  2N_{v^2}=\prod_p(M_p+R_p)-M-(2^z-1).
\]
The subtractions remove the zero idempotent and then the root
\(y=0\) on each surviving idempotent mapping to zero. Since
\(p\equiv1\bmod4k\) throughout, reducing before halving proves (2).
In particular any killed coordinate forces even parity. If all
coordinates survive, the lower digits agree with \(N_1\) even at
a partially divisible square. When \(z\ge n+1\) they all vanish.

## Finding many small prime powers under a match at 1

In the composite case the
[fixed-square argument](fermat-fixed-square-counts.md#how-a-false-match-would-concentrate-the-prime-divisors)
gives \(r\ge m+1\) from \(N_1\equiv1\bmod2^b\) alone.
This also follows from \(3^r\equiv3\bmod2^{b+1}\), since the order
of 3 is \(m\) there and \(P\) cannot be a proper power.
We show that at least \(n+2\) of the maximal prime powers \(q=p^e\)
in \(P\) satisfy
\[
                         q\le 1+4kD .                           \tag{3}
\]

Write \(q=1+4kt\). These indices are distinct. On an interval
of length \(T\), the
[larger sieve bound](fermat-fixed-square-counts.md#removing-41-and-31-by-a-finite-sieve)
in (4) there applies separately to each of two admissible classes
of \(t\bmod3\). Indeed the sieve only uses coprimality of the
progression value to the primes through 16000. Every prime power
here has that property and an interval shift changes the progression
constant alone. Thus the combined count is at most
\(T/5.85+4500002\).

Suppose at most \(n+1\) indices lie below or at \(D\). There remain
at least \(m-(n+1)\) above \(D\). In order these satisfy
\[
 \frac{t_i}{m}\ge
 \frac74+\frac{117}{20}\max(0,i/m-1/29),
\]
since \(4500002<m/29\). Divide the first \(m\) ordinal positions
into 32 equal blocks, using the formula as a numerical lower bound
and then dropping the last \(n+1\) positions. The product of the
32 left endpoint values exceeds \(4.03^{32}\), an integer comparison
in the checker below. Each value is below 8. Consequently
\[
   P>\frac{(4.03\cdot4km)^m}{(32km)^{n+1}}>2^k+1.
\]
For the second inequality \(16km\ge2^{2^l}\) and
\((403/400)^{128}>2\), whereas
\(m/128>(n+1)(2n+5)+1\). The latter follows from
\(m\ge2^n/(2n+4)\), checking \(n=33\) and comparing consecutive
ratios. This contradiction proves (3).

## Forcing the displacement to vanish on these coordinates

Put \(g=3/2\bmod P\). We have
\(z_E-z_0\equiv28(g^E-1)\), and 28 is a unit.
For each \(q=p^e\) in (3), \(\varphi(q)/(4k)\) is a positive
integer at most \(D\). Hence \(\varphi(q)\mid E\) and
\(g^E=1\bmod q\). The strengthened conclusion on the displaced
count follows from (2). Conversely if \(N_s\equiv1\bmod 2^b\),
(2) forces \(z=0\) and the same match at 1. A composite would
then have the killed coordinates just found.

At a prime \(g\) is a nonsquare since 3 is and 2 is a square.
Its order is therefore \(Q\). Also \(E<Q\) by
\[
 \operatorname{lcm}(1,\ldots,D)\le 4^D,\qquad
 \log_2 E\le n+2+7m/2<k.
\]
For the elementary lcm bound, every prime power between
\(\lceil D/2\rceil\) and \(D\), excluding the lower endpoint,
contributes a factor of its prime to the central binomial
coefficient by the factorial valuation formula. Thus the new
lcm divides the old lcm through \(\lceil D/2\rceil\) times the
central binomial. The latter is at most \(2^D\) in even width
and \(2^{D-1}\) in odd width by the two equal maxima.
Induction gives the bound. Hence \(s\) is a nonzero square at a
prime, \(N_s=1\), and (1) follows by the binary Pascal rule.

## The two moving low bits on the same branch

**PROVED for \(n\ge3\).** For integer \(i\) write
\[
  x_i=28g^i-1,\qquad A_i=N_{x_i}\bmod2,\qquad B_i=N_{27x_i}\bmod2 .
\]
This modular sequence starts at 27. Its first \(E+1\) sites above
are exactly the residues of the indicated positive odd trajectory.
A reversal identity valid even at nonunits is
\[
 N_{g^{-i}-28}=
   \begin{cases}N_{x_i}&i\text{ even},\\ N_{27x_i}&i\text{ odd}.\end{cases}
\]
Indeed the reversed argument is \(-g^{-i}x_i\).
Multiplication by a square unit preserves each half-count by
permuting opposite pairs of roots. Both \(-1\) and 2 are squares
locally and hence globally. Thus the multiplier is a square
times \(27^{i\bmod2}\).

The ranks of the spaces generated by all temporal translates
over \(\mathbb F_2\) are
\[
\begin{array}{c|cc}
   &A&B\\ \hline
 P\text{ prime}&Q&Q-k+2\\
 P\text{ composite}&<Q/(4k)&<Q/(4k).
\end{array}
\]
At a composite \(4k\mid\operatorname{ord}_P(3)<Q/(4k)\)
by the [order bound](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts).
Since 2 has order \(2k\), this supplies a period for both sequences.
At a prime \(x_i\) traverses all residues except \(-1\) once per
period \(Q\). The sequence \(A\) has odd weight \(Q/2-1\), giving
full rank because \(1+T^Q=(1+T)^Q\).
For \(B\) the exact Pascal fold with \(S\) the one-step shift is
\[
          (1+S)^{Q-k}B_i=\bigoplus_{j=0}^{Q/k-1} B_{i+kj}
                       =1+i\bmod2.                              \tag{4}
\]
This alternating output has rank two. As \(1+S\) is nilpotent
on this prime period, the first annihilating power for \(B\) is
\(Q-k+2\), proving the rank.

Here is a proof of the fold. We first have the unconditional
Jacobi identity
\[
        \left(\frac{1-4^u}{P}\right)=(-1)^u,\qquad 0<u<k.
\]
Set \(t=\gcd(u,k/2)\), \(V=4^t\). The two positive numbers
\(4^u-1,\ P\) are of the forms \(V^a-1,V^b+1\) with coprime
exponents and coprime values. The latter follows since 4 has
order \(k\) at every prime divisor of \(P\).
Apply the Euclidean algorithm to the exponents, evaluating
the Jacobi symbol between the two numbers. At least one sign is
always plus, so quadratic reciprocity has no sign cost. Reducing
against a minus denominator preserves the plus numerator sign.
Reducing against a plus denominator may change the sign in the
numerator and extract an overall minus, harmless modulo that
denominator. Thus the final pair with exponents one must be
\(V-1,V+1\), since equal signs contradict coprimality.
The result is \((2/(V+1))\), negative precisely when \(t=1\).

At a prime \(B_i\) records nonsquares, taking zero at the zero
argument. If no \(x_{i+kj}\) is zero, their product is
\(1-(28g^i)^{Q/k}\). Write \((28g^i)^{Q/k}=4^u\) since both
4 and \(g^{Q/k}\) have order \(k\). Then \(u\bmod2\) is the
nonsquare bit of \(28g^i\), which is \(1+i\bmod2\) since
\(P\bmod7\) is 3 or 5 and \(7\) is a nonsquare by reciprocity.
The Jacobi identity gives (4). If the product is zero, omit the
single zero argument. The remaining product is \(-Q/k\) by
differentiating \(X^{Q/k}-1\) at 1. This is a square, agreeing
with \(u=0\). The first equality of (4) uses exactly the set
bits of the Pascal row \(Q-k\).

**OPEN.** The rank gap and the return in (3) are conditional
on the indicated arithmetic branch. Proving that the displaced
count misses the prime pattern for all \(n\ge33\) remains open.

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_collatz_fixed_masks.py)
performs the rational block comparison for (3), tests the Jacobi
identity at all \(0<u<k\) for \(3\le n\le10\), and directly
computes both ranks and (4) at \(F_3,F_4\). It checks (2) modulo
eight and the reversal at all residues of
\(17\cdot97,17^2\cdot113,17^3\cdot97,17\cdot97\cdot193\).

    python3 -B 04-computation/experiments/fermat_collatz_fixed_masks.py


<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
sieve block floor > 4.03, D 234881024
Jacobi reductions 2032
F 3 ranks 256 250
F 4 ranks 65536 65522
aux 1649 killed-coordinate histogram [1536, 112, 1]
aux 32657 killed-coordinate histogram [30464, 2176, 17]
aux 476561 killed-coordinate histogram [470016, 6528, 17]
aux 318257 killed-coordinate histogram [294912, 23040, 304, 1]

44cfb04ac73101958741aed8de92fe21902677e663708da150b842dbf0d71d6e fermat_collatz_fixed_masks.py
d087b63d8c7ef2c02406482ae5be7f410b84c337ba73f8a69709595bffc5c9ad stdout
```

</details>
