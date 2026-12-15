# Every sublogarithmic sibling budget, including arbitrarily slow losses

**PROVED using the arithmetic large sieve.** Let \(p_i\) be the odd primes,
\(g_i=(p_{i+1}-p_i)/2\), and take adjacent absolute differences of the
half-gaps. Start at \(g_i\). At each step extend the current input interval
one gap to the left or right. Of the two parents of the new apex, one is
the old apex. Pay the integer height of the other parent, the sibling.
Let \(M_d(i)\) be the minimum total payment over **all** such paths of
length \(d\), allowing turns. The first sibling is a positive gap, so
\(M_d(i)\ge1\) for \(d\ge1\).

Write \(L=\log X\), fix \(0<\epsilon\le1\), and let
\(I=[x,x+H]\), \(X\le x\le2X,\ X^\epsilon\le H\le X\). For integers
\(1\le T\le L/2\) put \(q=\log(L/T)\), \(d=\lfloor q/\log2\rfloor\).
Then
\[
 \#\{i:p_i\in I,\ M_d(i)\le T\}
 \ \ll_\epsilon\ \frac H L
 \exp\!\left(-\frac{q^2}{4\log 2}
      +O_\epsilon\big(q\log\log(3q+3)+q\log(1+q/T)\big)\right).       \tag{1}
\]
For **every integer \(B\ge1\)** there is also the bound
\[
 \#\{i:p_i\in I,\ g_i\le B,\ M_d(i)\le T\}
 \ \ll_\epsilon\ \frac H L\frac B L
 \exp\!\left(-\frac{q^2}{2\log 2}
      +O_\epsilon\big(q\log\log(3q+3)+q\log(1+q/T)\big)\right).       \tag{2}
\]
The leading coefficient in the exponent doubles for bounded multiples
of \(L\). Taking \(B=T+1\) also exhibits a small factor \((T+1)/L\)
for the origins that need to pay the least to lose their excess.

Thus **every** \(T=o(\log X)\) gives \(o(H/\log X)\) exceptions. No
lower bound on the rate at which \(q\) diverges is required. On the
dyadic interval \(I=[X,2X]\) this gives a density-one statement by the
prime number theorem. For short intervals the normalization is \(H/L\)
without any assertion that the interval contains that many primes.

The [earlier quadratic estimate](gilbreath_rare_affordable_origin_quadratic_loglog_20261214.md)
required \(\log\log\ell=o(q)\), where \(\ell=\log L\). Its uniform
collision bound had to cover the full physical span even when \(d\)
grew extremely slowly. Here the signed path coordinates allow the
prime-pair differences to be averaged in **different** directions, on
the actual simplex of sibling heights. This uses the idea behind the
[common translation average](gilbreath_actual_prime_loglog_depth_small_alphabet_sieve_20261214.md)
when there is no common free translation of the raw gaps.

## 1. Signed coordinates for paths that turn

First suppose \(g_i\le B\) with
\(1\le B\le B_*=\lceil L\exp(q^2/(4\log2))\rceil\).
Thus \(\log B=O((\log L)^2)\). Fix a direction word and the signs of the
adjacent comparisons throughout the resulting triangle. There are at
most \(2^{d+d(d+1)/2}\) choices including all turns and ties. On each
choice the \(d+1\) input gaps are integral linear forms of
\[
     1\le g\le B,\qquad v_0,\ldots,v_{d-1}\ge0,\qquad \sum_r v_r\le T,
\]
where the variables are integers, \(g\) is the origin, and \(v_r\) is
the sibling in row \(r\). First find all path heights forward from
\(g\) and the \(v_r\) using the given signs. Then recover each row in
reverse order from its path height and the known signed adjacent
differences. This inverts the forward signed map over the integers, so
the coordinate change is unimodular. Only the parameters yielding a
valid positive gap word with these signs count. We can enlarge the
averaging domain when the summands are nonnegative.

All coefficients have magnitude \(\exp(O(d))\). To see why repeated
turns do not introduce a factorial, let \(A_r(m)\) bound any absolute
coefficient at distance \(m\) from the path site in row \(r\), taking
zero for missing sites. Each carried height has coefficients of
magnitude at most one. To reach a site \(m\) places away sum \(m\)
signed entries of row \(r+1\) from the intervening comparisons. Their
distances from the next path site are either \(0,\ldots,m-1\) or
\(1,\ldots,m\), since it lies at one of the two comparisons incident
to the path. Hence
\[
 A_r(m)\le 1+\sum_{k=0}^m A_{r+1}(k)
 \ \le\ (d-r+1)\binom{m+d-r}{m}.
\]
The second inequality follows inductively by the hockey-stick identity
from the final apex. In particular each physical difference of prime
offsets is a nonzero linear form with coefficients \(\exp(O(d))\).
Nonvanishing as a form follows from invertibility and the fact that
such a difference is twice a nonempty consecutive sum of input gaps.
The full packet has span \(X^{o(1)}\), so all its primes exceed \(X/2\)
when the marked origin is in \(I\).

## 2. A collision average on the simplex

Put \(u=d+2,\ J=\binom u2,\ z=u^4\). For \(n\ge1\) define
\[
       F(n)=\prod_{p\mid n,\ p>z}(1+u/p).
\]
We have \(\sum_{1\le n\le Z}F(n)^J\ll Z\), uniformly in \(u,Z\).
Expanding the nonnegative divisor sum bounds the mean by
\(\prod_{p>z}(1+((1+u/p)^J-1)/p)\). Its log is \(O(Ju/z)=O(1)\).

Let \(D\) denote any one of the \(J\) physical pair differences.
Average over all \(B\binom{T+d}{d}\) parameter choices. Among variables
with nonzero coefficient in \(D\), select one with the largest upper
bound, comparing \(B\) for the origin to \(T\) for each sibling. Inactive
variables do not affect \(D\), whatever their range.

If the selected variable is \(g\), hold all siblings fixed.
Distinct \(g\)'s give distinct values of \(D\), with positive values
at most \(B\exp(O(d))\). This bounds the average of
\({\bf1}_{D>0}F(D)^J\) by \(\exp(O(d))\), with the expression defined
as zero for \(D\le0\). If the selected variable is a sibling, hold the
other siblings and \(g\) fixed. The positive values are distinct as
that sibling varies and bounded by \(T\exp(O(d))\).
There are \(\binom{T+d-1}{d-1}\) choices of the remaining siblings.
The cost after division by the simplex size is at most
\[
    \exp(O(d))\,T\frac{\binom{T+d-1}{d-1}}{\binom{T+d}{d}}
         \le d\exp(O(d)).
\]
Hölder over the \(J\) pairs now bounds the sum of
\(\prod_D F(D)\) on valid choices by
\(B\binom{T+d}{d}\exp(O(d))\). The exponential coefficient bound
enters only once. Averaging only over the marked gap would fail even
at depth one, where the other physical gap equals \(2v_0\).

## 3. Counting actual translations

For fixed valid parameters the origin prime is the translation
variable in \(I\), with \(u\) specified distinct offsets, possibly
negative. Use [Montgomery–Vaughan, Corollary 1](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)
with modulus bound \(\sqrt H\), keeping sieve primes
\(z<p\le Y=H^{1/(32u)}\). If \(\nu(p)\) offsets are occupied modulo
\(p\), these classes with sign reversed are forbidden since the actual
prime sites exceed \(Y\). The unrestricted product of the squarefree
denominator weights is \(\prod_p(1-\nu(p)/p)^{-1}\). The expected log
of the modulus under these weights is at most
\(u\sum_{p\le Y}(\log p)/p\le2u\log Y\), so truncation retains at
least half that product. The large sieve therefore bounds the count by
\[
 \ll H\prod_{z<p\le Y}(1-\nu(p)/p)
 \ll H\left(\frac{C_\epsilon u\log u}{L}\right)^u\prod_D F(D).
\]
Indeed replacing \(\nu(p)\) by \(u\) costs a ratio at most
\(1+(u-\nu(p))/(p-u)\). Each unit of lost occupancy requires a
colliding pair. Since \(1/(p-u)\le u/p\), the pair factors pay for
the entire ratio. Mertens' bound and \(1-u/p\le(1-1/p)^u\) give
the displayed main factor.

Combine §§1–2 and \(\binom{T+d}{d}\le(e(T+d)/d)^d\). The capped
count is at most
\[
 \ll_\epsilon \frac H L \frac B L
 \exp\left(-dq+\tfrac12(\log2)d^2+
 O_\epsilon\big(d\log\log(3d+3)+d\log(1+d/T)\big)\right).
\]
Here \(d^{-d}\) from the simplex cancels \(u^u\) up to a polynomial.
Completing the square in \(d\) proves (2) through \(B_*\).
For all seeds take \(B=B_*\). The discarded count is at most
\(1+H/(2B_*)\) by disjointness of consecutive prime gaps, allowing
the last one to cross the interval boundary. As \(B_*=X^{o(1)}\)
and \(H\ge X^\epsilon\), this proves (1). For \(B>B_*\), (2) follows
from (1), since \(B/L\ge\exp(q^2/(4\log 2))\).

## Consequence and remaining obstruction

Let \(D_*=\lfloor\log_2 L\rfloor\). For every fixed \(a>0\),
\[
       \sum_{p_i\in I}(L/M_{D_*}(i))^a\ll_{\epsilon,a} H/L.
\]
Indeed \(M_d(i)\) is nondecreasing in \(d\). Apply (1) at thresholds
\(\lfloor L2^{-j}\rfloor\ge1\) for \(j\ge1\). The resulting tails
decay as \(\exp(-c j^2)\) for large \(j\), summable even after
multiplication by \(2^{a(j+1)}\). The rest use the ordinary
Brun–Titchmarsh upper bound. In particular if a depth tends to infinity
arbitrarily slowly, then for any \(T=o(L)\) one may increase \(T\)
to \(\max(T,\lceil L2^{-d}\rceil)\) for that depth \(d\), still
\(o(L)\), and apply (1) at the corresponding shorter depth.

On a path carrying the larger parent each step, the value lost is
exactly the total sibling payment. Thus a gap of size at most \(T+1\)
cannot supply a value above one at depth \(d\) or later unless counted
by (2) with \(B=T+1\). The estimates do not show that the payment exceeds the actual
seed minus two at every origin. Larger seeds, exceptional placements,
and the relation of the chosen path to the anchored prime wall remain
uncontrolled.

## Finite replay

    python3 04-computation/experiments/gilbreath_signed_path_sieve.py
    python3 -O 04-computation/experiments/gilbreath_signed_path_sieve.py

**FINITE-EXACT.** The checker inverts all 16,932 direction and sign
charts of depths 1 through 4 on a full basis, including sign choices
which need not have a positive realization. It checks all intermediate
coefficient bounds. Independent path enumeration and a minimum-cost
recursion agree for all 2,457 positive words of length \(2d+1\) on
\(\{1,2,3\}\) with \(1\le d\le3\), starting at the center. A constant
word of ones pays just one however far it extends, a control against any
universal lower bound for arbitrary positive words.

At all 8,392 origins with \(100000\le p_i\le200000\), the counts with
\(M_d(i)\le g_i-2\) for \(d=1,\ldots,7\) are respectively 4,288,
3,131, 2,562, 2,086, 1,699, 1,383 and 1,147. These counts are necessary
tests of affordability, not counts of actual failures. Direct path
enumeration cross-checks every 128th origin starting with the first.
No numerical test supplies the asymptotic estimate.
