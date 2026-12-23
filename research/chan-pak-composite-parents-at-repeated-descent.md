# Repeated endpoint descent and the composite parents of prime counts

**PROVED with a finite rational certificate.** Consider the two operations below.

* **D** uses either [double-triangle matching](chan-pak-binary-collapse-of-triangle-blocks.md),
  any permitted prefixes and guards, any middle length and **any** middle
  word. Either output can be used.
* **S** uses any of the four [single-triangle pairs](chan-pak-flexible-triangle-endpoints.md)
  with any compatible parent word, again allowing either output.
  No approximation, tangent, slot or modulus condition is imposed.

A step takes an actual parent path count to an actual output count.
An output need only equal the next parent **as an integer**. One
may freely discard and rebuild the board at the same count between
steps. This relaxation includes any chain retaining the required boards.
Let \(\mathcal C\) consist of the terminal counts of **all** finite
chains containing at least one D, with an arbitrary starting count.
Then
\[
 \limsup_{X\to\infty}
    \frac{\#\{p\le X:p\ {\rm prime},\ p\in\mathcal C\}}{\pi(X)}<0.099,
 \qquad
 \limsup_{X\to\infty}
    \frac{\#\{p\le X:p\ {\rm prime},\ 7p\in\mathcal C\}}{\pi(X)}<0.115.
                                                                  \tag{1}
\]
Allowing also S-only chains with depth tending to infinity does not
increase either bound. In particular even arbitrary interleaving
and unrestricted intermediate re-realization cannot turn this pair
of operations into a universal repeated descent.

For either target and any fixed \(B_*\), only \(o(X/\ln X)\) primes
up to \(X\) admit such a chain in which **any** count from the
parent of the last D through the penultimate count has at most
\(B_*\) distinct prime factors. Thus the prime or seven-times-prime
reduction does not generally stay within those two types of
integers on its way down.

These are results about these edit rules. A bounded number of S
operations from a freely chosen input, a new placement, or a
different family of final comparisons need not satisfy (1).
[Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
remains open here.

## Four ways to triple a count

At S the possible outputs are \(3h+d\) for input count \(h\).
The permitted pair of corrections is determined in part by the
real scale. Use the product ranges of the four endpoint rows in
the single-triangle proof, now with closed ends for necessity.

| interval for \(h/2^l\) up to \(O(l2^{-l})\) | possible \(d\) |
|---|---|
| \([5/16,15/32]\) | \(-4,-2\) |
| \([55/128,33/64]\) | \(2,4\) |
| \([513/1024,35/64]\) | \(8,10\) |
| \([33/64,3/4]\) | \(2,4\) |

Here \(l\) is the active word length, omitting the leading zero
in the last row. Its product formula differs from \(h\) by at most
\(l+1\). The endpoint inversion gives \(l=O(\log(2h))\).
The table is used only as a necessary test.

For \(x>0\), let \(D_2(x)=x2^{-\lfloor\log_2 x\rfloor}\in[1,2)\).
On the circle identifying 1 with 2, let \(m(x)\) count the distinct
corrections permitted by the table without the error at phase
\(D_2(x)\). Explicitly, test \(D_2(x)/2\) and \(D_2(x)/4\) for
membership and take the union. At interior points it is 2 or 4.
Put
\[
 B_j(x)=\prod_{i=0}^{j-1}m(3^ix),\qquad B_0(x)=1 .
\]
Take maxima only on open cells between the rotated
endpoints. Denote the maximum by \(b_j\).
For fixed \(j\) the actual count after \(i\le j\) steps is
\(3^ih+O_j(1)\), so away from shrinking neighborhoods of this
finite set of boundaries the number of correction strings is at
most \(B_j(h)\). The boundary costs will be treated separately.

**FINITE-EXACT.** At \(N=106\), cutting at 1, 2 and
\(D_2(a/3^i)\) for all table endpoints \(a\), \(0\le i<N\),
gives 637 open cells. Testing one rational midpoint per cell gives
\[
 b_N=2^{162},\quad
 \tau=b_N/3^N<2/125,\quad U=\sum_{j<N} b_j/3^j<62,\quad
 U/(1-\tau)<63,\quad U\tau/(1-\tau)<1.                    \tag{2}
\]
For general \(j\), splitting the product gives \(b_{i+j}\le b_i b_j\).
Consequently the entire sum of \(b_j/3^j\) is below 63 and its
tail starting at 106 is below one. The saving comes from keeping
the position on the dyadic circle while multiplying by three.
Using the largest local branching at every step loses this saving.

## Long strings of S cost zero relative prime density in the limit

Fix \(k\), take the last \(k\) steps to be S and allow any initial
integer \(h\). For a terminal count \(b p\), with \(b=1\) or \(7\),
\(p\le X\) prime, we need \(h=O_k(X)\).
Discard the bounded initial values and all \(h\) within
\(O_k(\log X)\) in absolute units of a dyadic multiple of any
of the \(O(k)\) cut points for \(k\) steps. These exceptional
integers yield at most \(O_k((1+\ln X)^2)\) terminal values since
there are at most \(6^k\) correction strings, and the number of
dyadic scales for positive integers can be restricted to
\(O_k(1+\ln X)\). The error in the table and the finite additive
corrections have now been absorbed.

There are at most \((8k+1)b_k\) strings on the remaining cells,
each specifying one class of \(p\bmod 3^k\), because \(b\) is a
unit there. For clarity an elementary upper bound per class is
\[
       (12+o_k(1))X/(3^k\ln X).
\]
Indeed use the square weights of the
[prime capacity proof](chan-pak-prime-capacity-of-three-to-five.md)
with cutoff \(z=X^{1/4}\) and divisors prime to six on the
progression. Each lcm test counts \(X/(3^k[d,e])+O(1)\)
terms by coprimality. The errors sum to \(O(z^2)\) by the unit
weight bound and small primes contribute at most \(z\). The
reciprocal weight denominator is at least \((\ln z)/3+O(1)\).
It follows that the upper proportion for \(k\) terminal S steps
is \(O((k+1)b_k/3^k)\), tending to zero by (2).
Here \(X\) tends to infinity first, and then \(k\) tends to infinity.
In particular this argument requires no equidistribution theorem
with a growing modulus.

## Count by the last double-triangle operation

We now bound the contribution of D followed by exactly \(j\) S
steps, with \(j\) fixed. The count directly after D is
\[
 h=9G(A\,w\,\overline B)+c+\delta,\qquad \delta=0,2,
\]
using the [two guard rows](chan-pak-prime-capacity-of-three-to-five.md).
Write \(n=|w|\), \(q=9AB\), and let
\[
 I_{AB}=[9AB,9(A+1)(B+1)],\qquad
 b_j(A,B)=\max_{x\in I_{AB}} B_j(x)
\]
where we keep only open cells meeting the interval in positive
length, allowing dyadic rescaling. The terminal height is
\(3^j h+e\) for some integer \(e\) determined by the corrections.
Since every S correction is at least \(-4\), and \(c\ge2\),
the exact lower bound is \(3^j q2^n\).

For each fixed \(A,B,j\), we justify using \(b_j(A,B)\) **before**
the prime sieve. It would be invalid to bound the number of
correction choices for each word and then presume those choices
independent of primality. Write \(\nu\) for binary value,
\(\ell=|A\,w\,\overline B|\), and let \(s,t\in[0,1)\) be the
binary fractions following the leading \(A,B\) in the word
and its reverse complement. The inversion estimate gives
\[
       h/2^n=9(A+s)(B+t)+O_{A,B}((n+1)2^{-n}).
\]
Fix the first and last \(a=\lceil4\log_2(n+1)\rceil\) middle bits
for all sufficiently large \(n\). They select one of \(2^{2a}\)
squares of side \(2^{-a}\) for \(s,t\), each with exactly
\(2^{n-2a}\) words. The fractions have disjoint prescribed bits.
Remove squares where the product can meet any rotated boundary
including a margin of \(2^{-a}\) in product units. This removes
\(O_{A,B,j}(2^a)\) squares, since for each fixed first-coordinate
interval the product is increasing in the second with derivative
at least \(9A\), and there are finitely many relevant boundary
levels. This absorbs the vanishing product error and all the
S-step errors. These words cost \(O_{A,B,j}(2^n/n^4)\) even
without sieving. On each remaining square one common list of at
most \(b_j(A,B)\) correction strings works for every word
as a list of candidates.

On a fixed square and for any listed string, the terminal expression
is \(3^{j+2} G + \mathrm{constant}\). Its multiplier is a unit
at all the sieve moduli, just as 9 was. The free interval has
length \(n-2a\sim n\). Thus (6) in the prime capacity proof
still applies, with \(62\cdot6/\phi(6b)\) divided by \(n\ln2\)
as the leading bound. Small primes below the sieve cutoff may
be discarded globally as there are only \(O_b(X^{1/62})\).
At \(2^n<X/(\ln X)^6\) count the words directly as in that proof.
These observations prove the claimed use of \(b_j(A,B)\).
For infinitely many \(A,B\) one first truncates the parameter \(r\)
at a fixed bound, uses \(6^j\) and the unpartitioned sieve on the
tail, and then lets the bound tend to infinity. The summable
\(1/(AB)\) in the prime capacity proof justifies this at fixed \(j\).

## Retaining the exact dyadic cutoff

Put \(Y=bX\) and define
\[
       W(Y,H)=2^{\lfloor\log_2(Y/H)\rfloor}/Y .
\]
This dominates half the total address mass divided by \(Y\)
at a fixed cutoff \(H2^n\le Y\), by summing \(2^n\) over all
eligible widths \(n\). The two possible D outputs give another
factor two. Put \(C_b=62\cdot6b/\phi(6b)\), so \(C_1=186\)
and \(C_7=217\). Using the prime number theorem as in the
capacity proof, the total upper proportion is bounded by
\[
  4 C_b \sup_{Y>0}
      \sum_{A,B}\sum_{j\ge0} b_j(A,B)W(Y,9AB3^j).             \tag{3}
\]
To see the order of the limits, keep only \(j<k\) initially.
All larger \(j\) have the last \(k\) steps S and are covered
by the preceding progression bound. The finite partial sum is
bounded by (3) for each \(k\), and the progression bound tends
to zero. This also handles S-only chains of divergent depth.

For \(r>100\), use \(W(Y,H)\le1/H\) and sum (2).
For \(j\ge106,\ r\le100\), use the tail in (2). At \(b=1\)
the combined upper bound on these omitted terms is
\[
 \frac{4\cdot186}{9}
   \left(\frac{3\cdot63}{96\cdot160\cdot100}+0.000285\right)
   <0.033732.                                              \tag{4}
\]
For the finite rectangle use the same 637 cells, now taking
the maximum only over cells meeting \(I_{AB}\) after rescaling.
The weight \(W\) is invariant under doubling \(Y\). On \(1\le Y<2\)
and with \(m=\lfloor\log_2 H\rfloor\), it equals
\(2^{-m-1}/Y\) before \(D_2(H)\) and twice that after, including
the point itself. Thus the sum decreases between jumps.
The exact checker sorts 26,606 distinct jump points, grouping ties,
and adds one copy of each jump numerator to the starting total.
The maximum occurs at \(Y=20351533095/17179869184\) and contributes
less than 0.459537 after the factor \(4\cdot186\). Together with
(4) this is below 0.494. Multiplying the bound by \(217/186=7/6\)
gives less than 0.577. The next step tightens these estimates to (1).

## The tightening step counts integers instead of strings

There is a second loss, even after allowing only the correct phase
intervals. An initial correction 0 or 2 on a D output followed by
an S correction 2 or \(-4\) can give
\[
                     3\cdot0+2=3\cdot2-4.
\]
These contribute a single sieve test. We now retain the complete
set of distinct corrections at every level.

For each open initial phase cell let \(E_i\) be the set of allowed
S corrections at \(D_2(3^ix)\), **divided by two**.
For \(j\) successive steps define
\[
 \mathcal V_j=\Big\{\sum_{i<j}3^{j-1-i}e_i:e_i\in E_i\Big\}.
\]
Use \(v_j=\max_x|\mathcal V_j|\) for the pure S estimate and
\(w_j(A,B)=\max_{x\in I_{AB}}|\mathcal V_j+3^j\{0,1\}|\)
when the initial D may use either reading. The final height for
each choice in the latter set is \(3^j(9G+c)+2z\) for one
integer \(z\). The phase comparison uses the same limiting
phase for both D outputs. Their difference of two is included
in the boundary allowance. Since the grid partitions used above
fix a common candidate list, they also fix this common set of
integer corrections. The modulus and the constant term of each
sieve test are independent of the free middle bits.
Submultiplicativity \(v_{i+j}\le v_i v_j\) follows by splitting
the sum at a fixed cut, and \(w_j(A,B)\le2v_j\).

**Exact finite recursion.** Read the correction digits from the
last one backwards. Starting with the carry set \(S=\{0\}\),
for each ternary output digit \(f=0,1,2\) replace it by
\[
  S_f=\{(s+e-f)/3:s\in S,\ e\in E_i,\ s+e\equiv f\pmod3\}.
\]
Discard empty sets. This is Euclidean division even for negative
integers. Distinct output digits give disjoint residues. For any
fixed string of output digits the set records exactly the
remaining integral quotients, by induction. At the end count
\(|S|\) for the pure case, \(|S\cup(S+1)|\) for the two D
readings. Memoizing the sum over next digits computes exact
cardinalities, including collisions seen only after several steps.

In (3), for the finite rectangle, replace \(b_j(A,B)\) by
\(w_j(A,B)\) and the factor 4 by 2. For tails use the original
factor 4 and \(v_j\). One can also replace 62 by 60 in the
limiting constants. Indeed for any fixed \(\epsilon>0\) the
length \(2m+28l+3=30\log_2 t+O(1)\) in the distribution proof
fits whenever \(n\ge(30+\epsilon)\log_2t\) for large \(t\).
The small orders still contract exponentially. Use sieve cutoff
\(2^{n/(60+2\epsilon)}/\sqrt b\) throughout, then take the
limsup in \(X\) before sending \(\epsilon\) to zero. Thus
the constants replacing \(186,217\) are \(180,210\).

### Allowing additional endpoints

At one end allow any ordinary prefix value \(0\le P\le H_0\),
written without leading zeros and empty for 0. Insert at 01
or 10, encoded by \(z=1,2\), and let \(1-J\) be the next bit.
The prefix including that bit has numerical value \(8P+2z+1-J\).
The two possible corrections are, from the single-triangle identity,
\(3P+2-[P\text{ odd}]-2J\) for 01 and
\(-3P-4+[P\text{ odd}]+2J\) for 10.
Match a left and a reversed right choice whenever the second
correction exceeds the first by two and the lower one is 2
modulo three. Require disjoint prescribed ends and allow any middle.
For \(H_0=3\) this gives exactly these eight triples
(left value, right value, lower correction).
\[
 (3,11,2),(5,4,-4),(10,11,2),(12,4,-4),
 (19,27,8),(21,20,-10),(26,27,8),(28,20,-10).
\]
The first value 3 here denotes 011 with the initial parent zero
discarded as before. For \(H_0=5\) the additional triples are
\((35,43,14),(37,36,-16),(42,43,14),(44,36,-16)\).
For each pair \(a,b'\) of values the necessary real interval
is \([ab',(a+1)(b'+1)]/2^{\ell(a)+\ell(b')}\) using ordinary
binary lengths. The previous lower cutoff still holds for all
these menus. Indeed the D correction is at least 98, and any
correction of size at least 8 stays at least 8 under \(x\mapsto
3x+d,\ d\ge-16\).

**FINITE-EXACT.** Repeating the open-cell calculation with the
integer carry recursion gives the following strict upper bounds.
Here \(U_v=\sum_{j<N}v_j/3^j\) and \(\tau_v=v_N/3^N\).

| menu | \(N\) | cells | \(\tau_v\) below | \(U_v/(1-\tau_v)\) below |
|---|---:|---:|---:|---:|
| original four | 53 | 319 | .000053 | 10.774 |
| all eight | 106 | 1168 | .007981 | 60.221 |
| all twelve | 106 | 1805 | .666 | 584 |

For the prime column the finite rectangle contributes at most
\(2\cdot180\) times the supremum of the corresponding sum using
\(w_j(A,B)\) in (3). Using \(v_j\) in (4), the omitted tails cost
at most
\[
 \frac{4\cdot180}{9}\frac{U_v}{1-\tau_v}
 \left(0.000285\,\tau_v+\frac{3}{96\cdot160\cdot100}\right).
\]
The table below rounds the rational results upward, with totals
computed before rounding. The septuple column multiplies by \(7/6\).

| menu | finite rectangle | tails | total primes | total septuples |
|---|---:|---:|---:|---:|
| original four | .096732 | .001697 | .098428 | .114833 |
| all eight | .491557 | .020367 | .511924 | .597245 |

This proves (1) and gives the eight-row bounds \(0.513,0.598\).
For all twelve rows the pure S tail still has vanishing relative
prime density as depth tends to infinity. The above estimate for
the mixed family with twelve rows does not give a bound below one.
No assertion about unrestricted larger prefixes follows.

## Each earlier count usually has many prime factors

Fix \(j,A,B,\delta\) and a correction string. Write \(z=G\).
Any of the specified proper earlier counts and the terminal count
have the form \(u(z)=az+e,\ v(z)=a'z+e'\) respectively.
Both slopes are powers of three. Their determinant is nonzero.
From the initial parent \(z\), D has strictly positive correction
at least 2, and any subsequent sequence of S operations retains
positive total correction, since the least update is \(c\mapsto
3c-4\). From any later proper count the correction up to the terminal
one is nonzero modulo three by the last S digit. In either case
the two linear functions have different roots modulo every prime
outside a finite set.

Take a finite set \(P\) of such primes, avoiding \(6b\), and put
\(Q=\prod_{p\in P}p\). The target prime may be taken larger than
every member of \(P\). Prescribe a residue of \(z\bmod Q\)
where \(v(z)\) is a unit. Repeat the square sieve excluding the
primes of \(Q\) and dividing its cutoff by \(\sqrt Q\).
The simultaneous divisibility tests now also fix \(z\bmod Q\).
The leading constant per class is divided by \(\phi(Q)\),
because the density factor \(1/Q\) is multiplied by
\(Q/\phi(Q)\) from the modified weight denominator.
Equation (5) in the capacity proof still controls the errors
for fixed \(Q\).

Among the \(\phi(Q)\) classes allowed by \(v\), the divisibilities
\(p\mid u(z)\) are independent Bernoulli events with probabilities
\(1/(p-1)\) by the Chinese remainder theorem. Their sum has variance
at most its mean, and the mean diverges as \(P\) exhausts the allowed
primes. Indeed the finite Euler products for the harmonic series
give divergence of the prime reciprocal sum, since the prime-square
tail converges. Chebyshev's inequality shows that the fraction with
at most any fixed number of these divisors tends to zero. Sum the
sieve bound over just those classes. As before, large \(j\) can first
be discarded by the progression bound, then large \(r\) by (2) of
the capacity note. For the remaining finite list take \(X\) to
infinity before enlarging \(P\). This proves the claim about
composite parents, including for numerical descent with unrestricted
changes of realizer.

## Scope of the obstruction

The [Pollock correction](chan-pak-pollock-and-the-ternary-ladder.md)
removes an additive term in a particular transition. The
[Fermat-scale construction](chan-pak-fermat-scales-and-prefix-tests.md)
has exact midpoint doubling. Both give genuine identities. Neither
changes the possible outputs of the last D or the available S
corrections at each scale. A proposed new step can be tested by
retaining its allowed real intervals and its count of distinct
integer corrections. The inequality \(b_N<3^N\) is a sufficient
obstruction to arbitrarily long S tails covering primes. Its
failure would give no converse.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_composite_parents_at_repeated_descent.py)
uses rational arithmetic for every interval, power-of-two reduction
and jump numerator. It checks the carry sets against direct expansion at each of the first five steps in every open cell. It includes overlapping and single-choice phase
controls, and tests the floor cutoff just below, at and above powers.

    python3 -B 04-computation/experiments/chan_pak_composite_parents_at_repeated_descent.py
    python3 -OB 04-computation/experiments/chan_pak_composite_parents_at_repeated_descent.py
