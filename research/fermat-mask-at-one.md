# The first of the two Pascal masks suffices at every width

**PROVED with a finite boundary calculation.** Put \(n\ge33\),
\(k=2^n,\ P=2^k+1\), and
\[
 L=\begin{cases}6&n=33,\\ \lfloor\log_2(2n-4)\rfloor&n\ge34,\end{cases}
 \qquad R=2^L,\qquad M=k/R,\qquad B=n-L+1.
\]
Here is a bound on the number of **distinct** prime coordinates.
\[
                     \boxed{1\le r=\omega(P)<M.}                \tag{1}
\]
In particular \(r<134217728\) at \(n=33\). The original
[two-mask theorem](fermat-fixed-square-counts.md) allowed one
extra population \(r=134217729\) after matching the first mask.
It then used the second mask to rule out that population.
We exclude it before looking at either count.

As there, count \(1\le y\le2^{k-1}\) satisfying
\(y^2\ne0,\ y^4=sy^2\bmod P\), and call this count \(N_s\).
Write \(a_s\) for the number of primes dividing \(P\) at which
the unit \(s\) is a square. For the original positions we obtain
\[
\begin{aligned}
 P\text{ prime}
 &\iff N_1\equiv1\bmod 2^B\\
 &\iff \binom{N_1+2^B-4}{2^B-4}=1\bmod2,                       \tag{2}\\
 N_{27}\equiv0\bmod2^B
 &\iff N_{27}=0\iff N_{27}\equiv0\bmod3\\
 &\iff \text{every prime divisor of }P\text{ is }2\bmod3.      \tag{3}
\end{aligned}
\]
Thus the first test needs only digits 2 through \(B-1\), inclusive.
At \(n=33\) these are the 26 positions 2 through 27. A
[separate sparse selector](fermat-sparse-fixed-digits.md)
uses 22 positions if permitted to reach bit 33. The two precision
budgets are different.

**OPEN.** It remains to force a one among the indicated digits
of \(N_1\) for every \(n\ge33\). The bound (1) rules out many
prime factors. It gives no lower bound beyond one. At a prime
there is only one nonzero idempotent, the pair of square roots
of 1 contributes one half-start, and both original masks pass.

## What the low bits now determine

Let \(b=n-l+1\) be the previous precision with
\(2^l+l\le2n+4\) maximal. Then \(B\le b\): for \(l\ge8\),
\(2^l\le2n-4\), and the smaller cases follow directly.
The [fixed count formula](fermat-fixed-square-counts.md#the-lowest-set-bit-counts-active-coordinates)
gives
\[
             1+2N_s\equiv3^{a_s}\pmod{4k}.
\]
As 3 has order \(2^{B-1}=M\) modulo \(2^{B+1}\), (1) means
the low digits specify the **integer** \(a_s\) for every unit
\(s\), with no ambiguity from complete turns. In particular
\(a_1=r\), and \(N_1\) cannot be zero modulo \(2^B\).
Since a Fermat number here is [never a proper power](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle),
\(r=1\) is precisely primality.

The recurrence \(V_i=(3^i-1)/2,\ V_{i+1}=3V_i+1\) has
\(V_i\equiv0,1\bmod4\) for even, odd \(i\) respectively.
A carry-free addition of \(2^B-4\) tests that all bits 2 through
\(B-1\) vanish. Only \(V_0,V_1\) in one period do this.
This proves (2). More precisely, if \(r\ge2\) the first nonzero
digit of \(N_1\) above bit 1 has index
\[
                        2+v_2(\lfloor r/2\rfloor).
\]
Indeed \(V_{2j}=(9^j-1)/2\) has valuation \(2+v_2(j)\), and
\(V_{2j+1}=1+3V_{2j}\).

For (3), \(a_{27}=0\) precisely when 3 is a nonsquare on every
coordinate, equivalent by reciprocity to \(p\equiv2\bmod3\).
In that case no permitted \(y\) exists. If \(a_{27}>0\), in
the exact product for \(2N_{27}\) each such positive coordinate
contributes \(1+2=0\bmod3\), since \(p\equiv1\bmod3\).
The subtracted zero-target product is prime to three, so the
difference is nonzero modulo three. This also deals with repeated
factors.

## A growing sieve for all \(n\ge34\)

Suppose \(r\ge M\). Order the first \(M\) primes as
\(1+4kt_i\) with \(0<t_1<\dots<t_M\). Put
\[
 s=\lfloor(n-2L-4)/2\rfloor,\qquad z=2^s,\qquad E=M/(16R).
\]
Then \(z^2\le E\), an integer, and
\(s\ge R/4-L-1\ge9R/64\), since \(L\ge6\).
All these primes exceed \(z\).

Take all odd squarefree \(d\le z\) and let
\(G=\sum_d1/\varphi(d)\). For the number \(A(T)\) of indices
\(t_i\le T\) we have
\[
                 A(T)\le T/G+z^2,\qquad G\ge 3R/64 .             \tag{4}
\]
To see the first inequality use the
[squared sieve weights](fermat-fixed-square-counts.md#removing-41-and-31-by-a-finite-sieve)
on this divisor-closed set, with no restriction modulo three.
Explicitly,
\[
 \lambda_d=\frac{\mu(d)d}{G\varphi(d)}
      \sum_{\substack{h\le z/d\\ \gcd(h,2d)=1}}
                   \frac{\mu^2(h)}{\varphi(h)}.
\]
The sum over candidates \(1\le t\le T\) of
\((\sum_{d\mid1+4kt}\lambda_d)^2\) dominates \(A(T)\).
Each lcm gives one class since \(4k\) is dyadic. The main term is
\(T/G\) by the same gcd expansion. Also \(|\lambda_d|\le1\):
the sum for \(G\) includes all products \(jh\) with \(j\mid d\)
and \(h\) as in the inner sum, and
\(\sum_{j\mid d}1/\varphi(j)=d/\varphi(d)\).
Thus the total error is at most \(z^2\).

For the lower bound, group odd positive integers by the product
of their distinct prime factors. For a fixed squarefree product
\(d\), the sum of reciprocals over **all** integers in that group
is \(\prod_{p\mid d}1/(p-1)=1/\varphi(d)\), including the group
of 1. The groups in \(G\) contain all odd integers through \(z\),
so \(G\ge\frac12\log z>s/3\ge3R/64\). Here and below \(\log\)
is natural.

Set \(c=3R/64\). We have \(t_i\ge i\) and \(t_i\ge c(i-E)\).
Switching bounds at \(E\) gives
\[
 \prod_i t_i\ \ge E!\,c^{M-E}(M-E)!
      =\frac{c^M M!}{c^E\binom ME}.
\]
The denominator has natural logarithm at most
\[
  E\log(c\mathrm e M/E)
  =M\frac{\log(3\mathrm e R^2/4)}{16R}<M/100,
\]
by the decreasing bound from \(R=64\). Since \(M!>(M/\mathrm e)^M\),
\[
 P>(4kcM\exp(-1.01))^M
   =\left(\frac{3\exp(-1.01)}{16} k^2\right)^M
   >(1.08\cdot2^{2n-4})^M>2^k+1 .
\]
The last step uses \(2n-4\ge R\) and \(RM=k\). This contradiction
proves (1) on the infinite range. The key change from the
fixed sieve is that \(G\) grows with \(n\) while the error
occupies a decreasing fraction of the list.

## The remaining index 33

**FINITE-EXACT.** The [small-prime-power estimate](fermat-collatz-fixed-masks.md#finding-many-small-prime-powers-under-a-match-at-1)
applies already if \(r\ge M\): after dropping at most \(n+1\)
terms it only uses \(M-(n+1)\) remaining indices. Here we
need just one small coordinate. Put \(D=7M/4=234881024\).
If all prime powers \(q=p^e\Vert P\) exceed \(1+4kD\),
order the first \(M\) as \(q_i=1+4kt_i\). On the interval
after \(D\), the cited bound gives
\[
 t_i/M\ \ge 7/4+(117/20)\max(0,i/M-1/29).
\]
The product of the 32 left endpoint values at \(i/M=j/32\),
\(0\le j<32\), exceeds \(4.03^{32}\) by the
[exact rational comparison](../04-computation/experiments/fermat_collatz_fixed_masks.py).
Consequently \(P>(4.03\cdot4kM)^M>2^k+1\), since
\(16kM=2^{64},\ 64M=k\). Thus some \(q\le1+4kD\) would be necessary.

The [fixed-width checker](../04-computation/experiments/fermat_mask_33.cpp)
tests every \(1\le t\le D\), omitting only \(q=1+2^{35}t\) divisible
by \(3,5,7,11,13,17\). These cannot divide \(P\), since each prime
factor of \(P\) exceeds \(2^{35}\). Of the 84,803,961 remaining
integers, **zero** have \(2^{2^{33}}\equiv-1\bmod q\). No
primality test on the candidates is needed. Each modulus is below
\(2^{63}\), so 128-bit unsigned products suffice. This proves (1)
at 33. It does not exclude larger prime divisors.

Both builds also compare with direct divisibility at \(F_5\)
for \(q=1+128t,\ 1\le t\le53000\), including both prime factors.
The second build starts the squaring at 2 instead of \(2^{32}\).

    clang++ -O3 -std=c++17 04-computation/experiments/fermat_mask_33.cpp -o /tmp/fermat-mask-33
    /tmp/fermat-mask-33
    clang++ -O2 -DCHECK_FROM_TWO -std=c++17 04-computation/experiments/fermat_mask_33.cpp -o /tmp/fermat-mask-replay
    /tmp/fermat-mask-replay

## Predictions and the uniform question

The predictions were recorded at `8c92e0eb0b` before the pull to
`f1aefb17d5`. The incoming [two-sided Pascal calculation](cauchy-gilbreath-two-sided-binary-plateau-pascal-seam.md)
was a useful prompt to look for a shared input behind multiple
readings. The mechanism here is the common exponent \(a_s\).
The research methods used were “Expose the obstruction first,
choose the scale second” and “Retain local incidence through
counting” in [Meta-patterns](../00-navigation/META-PATTERNS.md).

| Pre-pull idea | Outcome |
|---|---|
| The first different carry should locate a population bit. | The exact first nonzero index above bit 1 is \(2+v_2(\lfloor r/2\rfloor)\) for \(r>1\). |
| A carry beyond the original window could contradict the prime pattern. | [Six extra places](fermat-sparse-fixed-digits.md) allow a smaller set of queries. No such carry is compulsory at \(r=1\). |
| Complementing fixed sites and translating by 27 could force a second site. | A [single displaced mask](fermat-collatz-fixed-masks.md) works under a composite match. The existence of an extra site remains open. |
| Dropping one low digit could be compensated by a short Collatz path. | The original window needs only positions 2 through \(B-1\) at 1. A still shorter contiguous window along the actual short path remains open. |
| Later power images could add independent low bits. | [Fixed precision fails](fermat-fixed-square-depths.md). A moving window recovers the prime depths, and a different ternary read works with 27 counter states. |
| Projected sign data could admit prime-like impostors. | The [individual-digit lower bound](fermat-sparse-fixed-digits.md#why-22-is-sharp-in-a-specified-model) exhibits them in the formal model. Arbitrary coupled arithmetic observations are outside that result. |
| Joining intervals across the negacyclic boundary might force a missing start. | [The inverse-bit calculation](fermat-inverse-marks.md) shows every one-digit perturbation has a predicted side at a prime. An unconditional missing arrival is still needed. |

In particular even the identity of the predicted side at
\(1+2^9=27\cdot19\) does not settle the question. It specifies a
Jacobi sign. A proof that the corresponding actual half-square
count is even for every \(n\ge33\) would settle it.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
t through 234881024, wheel survivors 84803961, F33 congruence hits 0

bd4f2a5554ac1070cce446c10fca13060955e8abaac94ecfccfec2a0f03a673d fermat_mask_33.cpp
de91518ba50f61222adba5e1127eafa754672bef68fcc0935e7ea0458a83eca9 stdout
```

</details>
