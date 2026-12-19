# A deterministic set of starts at the prescribed Fermat carry time

**PROVED.** Put \(n\ge3,\ k=2^n,\ m=k/2,\ Q=2^k,\ P=Q+1\)
and work modulo \(P\). Use exactly
\[
            L=Q/(4k),\qquad z=3^L,\qquad J=1+2^m.
\]
With \(h(x)=\operatorname{popcount}(x-1)\bmod 2\) on positive
representatives of nonzero residues, the
[recursive carry comparison](fermat-carry-correlation.md) is
\[
 B_L(u)=h(zu)+h(Ju).
\]
The [tripling identity](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue)
gives this by telescoping. Use \(H=\langle2\rangle\) and compute
\[
 A=z/J,\quad \delta=h(A),\quad a=2^\delta A,\quad b=a^{-1}.
\]
Take starts \(u=r/J\) from the following list, omitting zero.
\[
\boxed{\quad r=1,\ b,\ 2^j+b\ (0\le j<2k),\quad
                  4^j+3b\ (0\le j<k).\quad}                    \tag{1}
\]
Then \(B_L\) varies on the entire space **if and only if** it
varies on this list of at most \(3k+2\) starts. In fact, for any
unit \(A\), the list detects exactly \(A\notin H\). It is
deterministic **given the fixed multiplier**. The starts depend
on that multiplier via its inverse. Computing it still involves
the full prescribed exponent.

There is a second conclusion for the prescribed \(A\). Every
nonzero entry of the first three groups of (1) is a unit. If
those groups pass but \(A\notin H\), then the final group has
at least **17** disagreements with the first read. Appending
\(r=4^j b+3\), \(0\le j<k\), gives at least **34** disagreements
in the two final groups combined, counted by their indices.
No prime divisor of \(P\) can divide two probes in those groups.
Thus either these lists detect variation on units or the probes
supply at least 34 distinct proper factors by taking gcds.
In particular the unit-only lists suffice if \(P\) has fewer
than 34 distinct prime divisors.

**OPEN.** At \(n\ge33\) it remains to force a disagreement
on (1) without a prior compositeness assumption. The characterization
reduces the exceptional alternative to an explicit paired-digit
condition and then resolves that condition except for rotations
themselves. By the [rank criterion](fermat-carry-moment-ranks.md),
excluding rotations of the actual multiplier for all those
indices would give the requested rank defect. The
[uniform carry bound](fermat-carry-uniform.md) shows that at those
indices any disagreement implies near balance over the full space.

## 1. The first list forces reversed pairs

Write \(D_a(r)=h(ar)+h(r)\). Since \(h(2x)=1+h(x)\),
we have \(h(a)=0\) and \(B_L(r/J)=\delta+D_a(r)\). In
particular \(D_a(1)=0\). If \(a\in H\), the normalization makes
\(a\in\langle4\rangle\), so all reads agree. Suppose now
\(a\notin H\) and the first three groups pass. Then \(h(b)=0\)
from the read at \(b\). Let
\[
 x_j=2^j a,\qquad y_j=2^{-j} b,\qquad
 T_j=v_2(x_j)\bmod2,\qquad V_j=v_2(y_j)\bmod2
\]
using positive representatives. Neither \(x_j\) nor \(y_j\)
can be \(-1\). Thus the identity
\(h(t+1)+h(t)=1+v_2(t)\bmod2\) applies to both. Since the
two compared arguments at \(2^j+b\) are \(1+x_j\) and
\(2^j(1+y_j)\), the first tests give
\[
                    T_j+V_j=j\pmod2 .                         \tag{2}
\]
Neither sequence has consecutive ones, even across the seam.
Indeed doubling a representative either increases its valuation
by one or subtracts the odd modulus after doubling. In the latter
case the result is odd. Reversing the index preserves this property.
At an even index both entries must be **zero**, since two ones
would force two zeros at the next odd index.

For the forward orbit \(2^j a\), a parity change from odd to
even has valuation one at the new position. The change from
even to odd occurs exactly \(k\) steps from a change of the
first kind, by negation. Both kinds therefore occur only at odd
indices. The same argument applies to the forward orbit of \(b\).
The low bits at indices \(1,\ldots,k\) in a forward orbit of
\(t\) are the binary expansion of \(t/P\) through \(k\) places,
hence the padded bits of \(t-1\). We conclude that these two words
have the forms
\[
 a-1=(\lambda_1\lambda_1\cdots\lambda_m\lambda_m)_2,\qquad
 b-1=(\mu_1\mu_1\cdots\mu_m\mu_m)_2 .
\]
Continue both sequences by complement after \(m\) positions.
At an odd index, an even representative has odd valuation,
because each run of even representatives starts at valuation
one on an odd index. Hence \(T_{2s-1}=1-\lambda_s\) and
\(V_{2s-1}=1-\mu_{1-s}\). Equation (2) now gives
\[
                     \mu_{m+1-s}=\lambda_s.                  \tag{3}
\]
This step uses the inverse multiplier, whose bits are forced
to be the reversal of the first word.

## 2. The final list counts transitions exactly

A word of pairs consists of base-four digits 0 and 3.
Multiplication of the residue by 4 shifts those pairs with
complementation at the seam. For any such residue \(x\notin H\)
we have
\[
                        h(x+3)=0.                             \tag{4}
\]
In fact \(x-1\) cannot end in all threes, which would mean
\(x=Q\). If the last digit is zero, adding 3 replaces it by
3. Otherwise the trailing threes become a final 2 with zeros
above it and the preceding zero becomes 1. Exactly two odd
popcount digits are then present, and there is no wrap.

For a residue \(t\) of paired digits, let \(w\) count changes
between consecutive pairs, including the comparison of the last
with the **complement** of the first. It is odd and equals the
signed binary weight of \(t\). Indeed the middle-third test of
the [weight formula](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue)
vanishes at the first bit of a pair. At the second bit it holds
exactly when the next pair differs, by the prefixes 011 and 100.
Thus \(h(3t)=1\), since \(h(t)=0\).

At \(r=4^j+3b\) write \(x=4^j a,\ t=4^{-j}b\). Then
\(D_a(r)=h(x+3)+h(1+3t)\). All these arguments are nonzero
by (4) and its proof. The first term vanishes, so the test
returns \(v_2(3t\bmod P)\bmod2\). When the first pair of
\(t-1\) is 00, \(t\le Q/4\), so \(3t\) needs no reduction
and the valuation is even. When the first pair is 11, \(t>3Q/4\)
and the representative is \(3t-2P\). This is odd for a last
pair 00 and exactly twice an odd integer for a last pair 11.
Thus disagreement occurs precisely when **both ends are 11**.
Over the \(2m\) shifts these are exactly the upward changes of
the complemented sequence of pairs. There are \(w\) of them.
Reversal preserves this count, so interchanging \(a,b\) gives
the same number of disagreements for \(D_b\). Since
\(D_b(s)=D_a(bs)\), these are the appended tests.

## 3. A norm excludes the first eight odd transition counts

In the paired branch define the signed polynomial
\[
 C(X)=1-\lambda_1-\lambda_m+
              \sum_{j=1}^{m-1}(\lambda_j-\lambda_{j+1})X^j .
\]
There are exactly \(w\) nonzero coefficients, each \(\pm1\).
Expanding the digit pairs with \(3=4-1\), then using (3) and
\(4^m=-1\bmod P\), gives
\[
             C(4)=b,\qquad C(4^{-1})=a\pmod P.
\]
Let \(\zeta\) have order \(2m\) over the complex numbers. The
element \(U=C(\zeta)C(\zeta^{-1})-1\) belongs to the real
cyclotomic subfield of degree \(m/2\). It is nonzero unless
\(w=1\). Indeed the mean of \(|C(\zeta^s)|^2\) over odd
\(s\bmod2m\) is \(w\) by orthogonality. If \(U=0\) all these
values are one. A single coefficient gives a rotation, excluded
here.

The real norm of \(U\) is divisible by \(P\). Its product over
odd \(s\) up to sign is an integer, and under the map
\(\mathbb Z[\zeta]\to\mathbb Z/P\) sending \(\zeta\) to 4
the factor for \(s=1\) vanishes because \(ab=1\).
The map exists since the minimal polynomial is \(X^m+1\).
Thus by the arithmetic-geometric mean inequality,
\[
        4^m+1=P\le |\operatorname{Norm}(U)|
                    \le (w+1)^{m/2}.
\]
It follows that \(w>15\), hence \(w\ge17\). This part uses
neither the tripling exponent nor any factorization.

## 4. Localizing the tests to units

For the prescribed \(A\), if at **any** prime divisor \(p\mid P\)
we had \(a\in H\bmod p\), then \(3^L\in JH\bmod p\). Here
2 has order \(2k\) and \(J^2=2^{1+m}\), so every element of
\(JH\) has order \(4k\). Since \(L\) is a power of two, this
forces the order of 3 to equal \(4kL=Q\). Therefore \(p=P\),
and \(a\in H\bmod P\). Consequently if \(a\notin H\), no
prime divisor can divide \(2^j+b\). In the rotation case any
nonzero \(2^j+b\) is a unit by the same order of 2 at each
prime. The probes \(1,b\) are units throughout.

Within either final group one prime cannot divide two probes
because 4 has order \(k\) modulo every prime divisor. A prime
dividing both \(4^j+3b\) and \(4^l b+3\) would give
\(9=4^{j+l}\bmod p\), so \(3=\pm2^{j+l}\bmod p\). Then
\(a=-3/4^j\in H\bmod p\), already excluded in the branch
under consideration. This proves the claimed alternative.

The [early orientation](fermat-early-pepin.md) gives \(3^{2L}\)
as an odd power of two at a prime, so \(3^L\in JH\) there by
cyclicity. Conversely the order argument just given forces
primality if \(3^L\in JH\). This explains exactly why the
rotation case remains the missing arithmetic step.

## 5. Finite controls

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_prescribed_carry_test.py`.
The checker tests every unit multiplier at \(k=8,16\). At width
16 the inverse test detects 33,696, the first shifts detect
31,808 more and just the 32 rotations pass. Since no actual
nonrotation there reaches the paired branch, the script also
checks **all formal paired reversals** at widths 8, 16 and 32,
without assuming they are inverses. For instance at width 8
the formal pair \((13,49)\) passes the first comparison identities,
but \(13\cdot49\ne1\bmod257\) and the second comparisons
disagree at exactly three shifts. At width 32 the 65,504
nonrotation formal pairs all give the predicted positive count.
These checks exercise the digit argument separately from the
inverse constraint.

Finally it computes the prescribed \(3^L\) for \(3\le n\le12\).
The two prime controls pass. At \(n=5\) the probe \(r=1+b\)
detects variation, at \(n=7,12\) the probe \(2+b\) does so,
and at \(n=6,8,9,10,11\) the probe \(b\) suffices. All these
witnesses are units. At \(3\le n\le9\) the script checks the
unit property on the whole first list and the disjointness of
prime divisors on the final lists in the nonrotation cases.
