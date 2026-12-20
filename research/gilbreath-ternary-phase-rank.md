# Independent prime cones and the two ternary sign choices

**PROVED for a hypothetical late direct failure.** This is a
simultaneous rank test on the same actual primes at every allowed
entrance depth. It does not rule out full cancellation by the
absolute folds.

Use the [independent folded cones](gilbreath-folded-cone-rank.md)
notation. Write \(q_i=6k_i-1+2z_i\) for the odd primes above
three, \(z_i\in\{0,1\}\), \(g_i=(q_{i+1}-q_i)/2\),
\(A_t=D^tg\), \(D=|S-1|\) denoting absolute adjacent difference,
\(S\) forward shift. Let \(N\) be a first failure on the direct
\(6,4,3,2\) branch, \(u\) the first row reaching three,
\(s<N\) the last earlier wall one and \(p=N-s\).
The [height-six strip](gilbreath-six-collatz.md#what-is-forced)
requires \(A_{u-1}=1\bmod3\) throughout the terminal cone
\([p,N]\) of half-gaps.

Fix integers \(K,d\ge1\), \(7/12<\alpha<1\) and
\(m=\lfloor N^\alpha\rfloor\). At all sufficiently large such
failures there are \(K\) disjoint intervals of \(8m\) top
half-gaps in the terminal cone with starts \(x_v\).
Use \(Kd\) columns, one at each \(x_v+e\), \(0\le e<d\),
of common length \(6m\). In a column use local coordinates
\(i=0,\ldots,6m-1\), taking extra inputs to the right when
needed. Quotienting out constants means testing linear independence
together with the all-ones vector.

* The **actual** columns of \(A_t\) have rank \(Kd\) modulo
  constants over both the binary field and the reals for every
  \(0\le t<m\).
* Set \(\nabla=S-1\) over the ternary field. At each start take
  one common sign choice \(\lambda=1\) or \(-1\) and compute
  \[
    B_0=g,\qquad B_1(i)=\lambda^i\nabla g(i),\qquad
    B_t=\nabla B_{t-1}\quad(t\ge2).
  \]
  The **same choice across all columns and dates** gives rank
  \(Kd\) modulo constants over \(\mathbb F_3\) for **every**
  \(0\le t\le u-1\). Here \(B_0\) uses the actual gaps.
  From the first comparison onward these are predictions.
  Changing the overall sign independently per column and per
  row of comparisons preserves the prediction ranks.
* If we use \(-1\), we also obtain the following extra condition
  on **every selected cone**. In each, the actual mod-three prime
  labels \(z\) have an odd period
  \[
          R=3^{\lceil\log_3(u+1+H)\rceil},
          \qquad H=4Kd^2,                                     \tag{1}
  \]
  on a consecutive interior interval of at least \(m\) primes.
  In particular the primes \(R\) ranks apart there agree modulo
  six. The ordinary choice \(+1\) suffices when
  \(u\le\exp(c(\log N)^{1/4})\) for a sufficiently small
  \(c=c(\alpha)>0\).

Here is the implication for the actual signs. Let \(Y_t\) be
the matrix of actual columns and \(E_t=Y_t-B_t\) the accumulated
correction, both modulo three. Let \(r\) denote ternary rank after
quotienting out constants. On these same columns
\[
    r(Y_t)+r(E_t)\ \ge Kd,\qquad
              r(E_{u-1})=Kd.                                  \tag{2}
\]
Indeed the second equality follows from the required strip.
For any pair of columns, disagreement at even one point modulo
three in the folded row would kill that strip. Instead the
hypothesis requires the entire predicted difference to be
cancelled pointwise. The rank in (2) is required of the **net**
corrections after propagation, even allowing their cancellations
against one another. Dropping one dimension of this rank at the
specified row would suffice to contradict the branch.

## Local ternary test

We start with a cluster of \(H\) consecutive candidate starts
at \(a,\ldots,a+H-1\). Test the length-\(2m\) prediction columns
at date \(t=u-1\) beginning at local index \(2m\).
We have \(u=o(m)\) by the [three-decrease estimate](gilbreath-three-decreases.md).
Call a choice good if the \(H\) columns tested are independent
modulo constants.

In coordinates based at \(a\), put \(C=\nabla^2 z\).
This is the true signed first difference of the gaps modulo
three. Since \(\nabla(\lambda^i F(i))=\lambda^i(\lambda S-1)F(i)\),
a failure of goodness implies for some nonzero polynomial
\(P_\lambda\) of degree below \(H\)
\[
           (\lambda S-1)^t P_\lambda(S) C=0                     \tag{3}
\]
on the test interval losing one position at the right.
Indeed the relation has constant output. One more difference
kills it. Every column uses the same **local** phase, so the
factor \(\lambda^i\) is common when combining columns.

Both choices cannot fail. Multiply each relation by the other
short polynomial. Then \(P_+P_-C\) is killed by
\((S-1)^t\) and \((S+1)^t\), which are coprime over
\(\mathbb F_3\). Bézout coefficients of degrees less than
\(t\) suffice, by reduction modulo the opposite factor. Thus
\[
                  P_+P_- (S-1)^2 z=0                            \tag{4}
\]
on the first \(m\) sites of the test interval, since the extra
shift cost is \(O(H+t)=o(m)\). This is a nonzero polynomial
of degree at most \(2H\). Remove its initial monomial by an
index shift. The resulting reversible linear recurrence is
impossible here. In the interior there is a constant run of at
least \(2H+1\) prime labels and a different label. If the run
is zero, the recurrence propagates those zeros both ways.
If it is one, plugging in the run shows that the polynomial
vanishes at 1, and the same argument applies after subtracting
one. A nonzero constant polynomial is included directly.

For the prime input in this and the next paragraph, any such
interior rank interval of length comparable to \(m\), bounded
away from its ends by a small fixed fraction of \(m\), contains
a full prime-value interval \([X,X+X^\tau]\), with
\(7/12<\tau<\alpha\), \(X\gg m\), \(X\ll N\log N\).
Indeed take \(X\) at a prime well inside it and use minimum
spacing. The prime interval contains the requisite run by the
[packet theorem](gilbreath-orientation-prime-packets.md) and
both labels by [short-interval balance](gilbreath-ternary-fold-corrections.md#two-inputs-on-the-actual-signs).

## When the ordinary prediction fails

For \(\lambda=1\), (3) gives
\[
                    (S-1)^{u+1}P_+(S)z=0.                     \tag{5}
\]
Apply the [recurrence splitting argument](gilbreath-ternary-fold-corrections.md#eliminating-the-other-recurrence-factors)
with spatial period one. We spell out why the large depth is
allowed for the periodicity conclusion. Discard at most \(H\)
initial labels to absorb any initial monomial, and factor the
remaining polynomial \(P_+\) as \((S-1)^b T(S)\) with
\(T(0)T(1)\ne0\). The observed word extends by the reversible
recurrence and splits as the sum of a sequence of period \(R\)
from (1) and one annihilated by \(T\), of bounded period \(W\)
depending only on \(H\). This uses coprimality and the identity
\((S-1)^R=S^R-1\). A constant \(T\) requires no second sequence.

Here \(RW=O_H(u+1)=o(m)\), so the sum is binary on an entire
common period. On each class modulo \(\gcd(R,W)\), at least
one summand is constant by the Chinese remainder theorem,
since two nonconstant ranges would sum to all of \(\mathbb F_3\).
On a run of constant prime labels the second summand is therefore
constant within each such class. A run longer than
\(W+\deg T\) forces this property globally by the reversible
recurrence for its difference at lag \(\gcd(R,W)\).
Thus the prime labels themselves have period \(R\) on the
interior claimed. The power in (1) may be a multiple of the
least period.

At the smaller depths stated above this is impossible by
[the odd-period imbalance argument](gilbreath-ternary-fold-corrections.md#two-inputs-on-the-actual-signs)
on an interior prime-value interval. At arbitrary allowed
depths we keep the period as an extra condition and switch
to \(-1\). The periodicity does not itself give a contradiction
there.

## Selecting the same columns in both characteristics

Use the [folded lag theorem](gilbreath-folded-lags.md) on
row \(m\), with fixed lag \(h=(2^H)!\), exponent strictly
between \(\alpha\) and one, and \(2K+2\) witnesses. As in
[the binary selection argument](gilbreath-folded-cone-rank.md#1-from-a-lag-mismatch-to-simultaneous-independence),
retain \(2K\) mutually separated sites \(j\) farther than
\(9m\) from the endpoints, with distinct parities at \(j,j+h\).
Put \(a=j-H-3m\) for each cluster. On the common local interval
\([3m,3m+h+H]\) the \(H\) consecutive binary columns of
\(A_m\) are independent. Indeed a relation with shift polynomial
\(S^b F\) and \(F(0)=1\) would force equality at the lag:
\(F\) divides \(1+S^h\) by the order of \(S\) in the ring
modulo \(F\), and the necessary shifted equations fit in the
interval. This uses ordinary independence at row \(m\).

At each cluster prefer the ordinary prediction if good.
Keep \(K\) clusters with one common good choice. Partition the
\(H\) candidates at a cluster into \(4Kd\) successive groups
of \(d\). Within either independence test the group spans are
a direct sum, using the quotient by constants for the ternary
test. After previous selections the span to avoid has dimension
at most \((K-1)d\) in each field. At most that many groups can
meet it nontrivially in the respective test, by independence.
Thus even the union of both exclusions leaves an available
group. Choose it and take its first start as \(x_v\). This
also leaves the interior periodicity interval inside the chosen
cone if the alternating signs were necessary.

A constant binary combination on the wide rows before \(m\)
would vanish on the test interval at \(m\) by Rule 90.
An odd minor with the added constant gives real independence.
A constant ternary combination of predictions at a date
\(1\le j<t\) would likewise vanish on the ternary test
interval at \(t\). For \(j=0\) the first difference kills a
constant before any sign multiplication. The margins cover
all these inputs. This proves all the simultaneous assertions.

## What must still be shown

Write \(\sigma_j(i)\) for the prescribed comparison sign,
including any optional columnwise overall changes of sign.
The exact recursion in each column is
\[
 E_0=0,\quad
 E_j=\sigma_j\nabla E_{j-1}+
       \big(A_j-\sigma_j\nabla A_{j-1}\big).
\]
These last terms vanish at ties and wherever the direction is
correct or the height divisible by three. The alternating choice
was introduced to retain information and can itself create a
large discrepancy. Even with the ordinary choice, (2) is a
necessary cost, not an upper bound on the discrepancies.
Nothing proved here compels the actual prime comparison signs
to fall short of that cost.

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/gilbreath_ternary_phase_rank.py).

    python3 -B 04-computation/experiments/gilbreath_ternary_phase_rank.py
    python3 -OB 04-computation/experiments/gilbreath_ternary_phase_rank.py

It tests the two choices, the loss of one site for constants,
and the obstruction (4) on finite words. It also tests the
joint selection and checks that real integer folds can cancel
a full rank of discrepancies even on consecutive primes.

**Hostile control on actual primes.** The nine consecutive primes
\[
 3505501,3505517,3505529,3505531,3505543,3505547,
 3505559,3505571,3505577
\]
give half-gaps \(8,6,1,6,2,6,6,3\). The apex has path
\(6,4,4,4,3,3,3,2\). On the last seven gaps the folded
and ordinary signed rows at date three are
\[
            Y=(1,1,4,1),\qquad B=(-19,17,-12,1).
\]
Take the two length-three columns starting one site apart.
After adjoining the constant, the determinants up to sign
are 9 for \(Y\) and 373 for \(B\). Thus \(Y\) is independent
modulo two and over the reals, \(B\) is independent modulo
three, and \(Y-B\) has the full required rank modulo three.
Every entry of \(Y\) is nevertheless one modulo three.
The leftmost top gap is already eight, so this is an interior
example and does not meet the first-failure hypothesis at the
original prime wall. The checker verifies consecutiveness by
trial division on the whole interval and traces the winners.

In fact moving this example's starting point farther left
cannot repair the wall with the same last-one date six.
The preceding prime is 3505493, adding half-gap four. The
last three readings at row six then become \(2,1,3\).
A first failure with that last-one date would require every
entry before the final value of three in this row to equal one, by the
[last-one identity](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-FIRST-FAILURE.md).
The entry of height two survives at the same distance from the right end
under every further extension.

The other controls enumerate every binary label word at
\((H,t,\text{length})=(1,2,11),(2,1,12),(2,2,13),(2,3,14)\),
including all 44 cases of simultaneous rank loss among
30,720 inputs. The run test removes the possible monomial
margins. The selection check uses two freely permuted bases of
four vectors after an initial fixed basis, with a fifth group
available in the last round. It checks 576 selections.
