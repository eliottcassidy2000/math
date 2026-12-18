# How many unselected auxiliary primes does a sign sensor need?

[The fixed-bank quotient law](https://github.com/eliottcassidy2000/math/blob/e9c82a4f5420dc86da8c0e74f70e4ecd78b10033/research/gilbreath-fixed-kummer-sensor-optimal-quotient-order.md) prices a deliberately chosen bank by its quotient order. [Littlewood's one-prime spectrum](https://github.com/eliottcassidy2000/math/blob/258bf9fa55aa18d8ca340fddf8344055753d04ad/research/gilbreath-signed-shell-kummer-sensor-spectrum.md) asks how often an unselected prime gives each strength. The following computes the exact law for an **unselected bank of s primes** at prime character order.

Fix support size k including 3. Independently draw s auxiliary primes from those up to U with Q≡1 mod r, excluding any ramified or support prime, then let U→∞. The same limit holds without replacement. After identifying the value group of each order-r power character with F_r, put the support's exponent reports into an s×k matrix. For odd prime r this matrix has the distribution of independent uniform rows, for every statistic invariant under scaling individual rows by nonzero constants. Chebotarev gives the mass of each row orbit, since the [odd Kummer extension](https://github.com/eliottcassidy2000/math/blob/4bb8b86a47720eb2d607e9252ed669e488fc3cf5/research/hardy-gilbreath-signed-shell-odd-kummer-sign-readout.md) has kernel (F_r)^k over the cyclotomic field and conjugation acts by a scalar. Choosing a random generator of each output group gives uniform representatives in those row orbits; the quotient order is unchanged by such choices.

Let J be the rank of the s×(k−1) matrix formed by all columns other than 3. Conditional on those columns, the marked column is uniform on F_r^s. So the probability that the bank detects the leading signal is P_s=1−E[r^(J−s)]. There are no intermediate strengths: the bit retains fraction 1−1/r if the marked column is outside the span, otherwise zero. In particular the exact formula, with n=k−1, is
```
P_s = 1 − r^(−sn) Σ_(j=0)^min(s,n) r^(j−s)
                ∏_(i=0)^(j−1) [(r^s−r^i)(r^n−r^i)/(r^j−r^i)].
```
The product counts rank-j matrices: choose their j-dimensional column space and one onto map from F_r^n to it, or factor a rank-j matrix into full-rank s×j and j×n matrices and divide by |GL_j|. Multiplying P_s by 1−1/r instead gives the expected *fraction* of leading signal retained.

For k fixed and r→∞, if s<k then P_s∼r^(s−k). Indeed an n-column, s-row matrix first needs a rank deficiency, and rank s−1 has probability asymptotic to r^(s−1−n). If s≥k then 1−P_s∼r^(k−1−s), since rank n has probability tending to one and the lower ranks contribute less. Thus the typical bank changes sharply at s=k; designing one special prime is a different problem.

## The quadratic character

In the general even-rank Kummer law, conductor relations impose parity constraints. At order r=2 itself, let R contain the subsets of supported primes whose squarefree product has quadratic discriminant dividing 2, as in the [exact obstruction theorem](https://github.com/eliottcassidy2000/math/blob/645173cd8e90934dd90e3029de60ea9addb4af41/research/gilbreath-signed-shell-even-kummer-exact-obstruction.md). The same random matrix argument applies to any such binary relation-space readout: if a relation involves 3, detection is impossible for every bank; otherwise the nuisance columns have k−1−dim R independent basis directions and the same formula holds with that n. At true character order 2 over ℚ the conductor restriction R is trivial. This reduction is not an assertion that all higher even orders can be treated as one F₂ bank.

## Example and checks

For support {2,3,5} and cubic characters, the limiting probabilities of detecting the signal are:
```
s=1:   2/27
s=2:   200/729
s=3:   13754/19683
s=4:   474320/531441
s=5:   13823282/14348907
```
These five values were checked by directly enumerating the two nuisance columns and their spans, without using the rank count formula. A detecting bank in this example sees two thirds, not all, of the leading ambient signal. The network of columns is the operative mark, not each auxiliary residue in isolation. The density model is of auxiliary-prime selection at fixed character order. It does not measure actual prime runs, and does not assert statistical independence of contiguous primes.
