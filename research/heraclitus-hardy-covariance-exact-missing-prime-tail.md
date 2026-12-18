# The pointwise covariance tail is determined by the primes missing from the length and stride

The [sharp wheel-multiple order](https://github.com/eliottcassidy2000/math/blob/d6ca3ca8d8f06e70bb9d56a4bc0e9731d4771dd6/research/hardy-littlewood-covariance-sharp-wheel-multiple-pointwise-tail.md) takes a supremum over lengths divisible by a wheel. One can instead fix **any** positive length H and stride s. For either the quadratic-digit or parallel-twin CRT model, let K be the centered covariance kernel, P_s its shift-invariant projection, and let the allowed prime set be the one for that model. Then
```
sup over integer x of |Σ_(0≤j<H) (I−P_s)K(x+s j)|
      ≍ B(H,s) := Σ_(p allowed, p∤Hs) p^(−3),
```
with absolute constants, uniform in H and s. In particular choosing exactly the shortest wheel multiple H=W_Y at unit stride already gives the sharp wheel-tail order. Raising W_Y to any fixed or varying positive integer power cannot change that order. An additional saving requires genuinely new prime divisors of H or s, not a longer interval with the same prime support. This is about local sieve forecasts, not actual prime counts.

**Upper bound.** Write K=∏(1+c_p)−1 where each c_p has mean zero. The five-point signed packet in the preceding result gives U_p=Σ_(x mod p)|c_p(x)|≤32p/(p−2)^4≪p^−3. In each product term, a prime dividing s is frozen and a moving prime traverses its whole residue group. The invariant projection discards the all-frozen terms. A surviving term sums to zero when every moving prime divides H, because H is then a multiple of the full moving period. Otherwise at least one prime in the term does not divide Hs. Bound a partial period by its full absolute mass, ≤∏U_p (including frozen local values). Sum the products by charging one missing prime. Since ∏(1+U_p) converges this is O(B(H,s)).

**Lower bound without changing H or s.** For a missing prime p consider its one-coordinate sum V_p(x)=Σ_(0≤j<H)c_p(x+sj). Its mean is zero, and
```
V_p(s)−V_p(0) = c_p(sH)−c_p(0).
```
Here sH≠0 mod p. The zero packet has weight 6 and every other packet weight is at most 4. Thus |V_p(s)−V_p(0)|≥2p/(p−2)^4 and the larger of its positive and negative extrema has magnitude at least p/(p−2)^4≥p^−3.

Take any finite subset J of the missing primes. Average the original sum over the starting coordinates outside J, keeping the phases in J fixed. This kills all terms involving another prime. Of the singleton terms on J, at least half the p^−3 mass admits a common sign with magnitude ≥p^−3 at some phase. Choose phases independently to realize them; choose phases with that sign (or zero) for the remaining singleton terms, using their zero means. The error from every product of two or more primes in J is bounded by
```
Π_(p∈J)(1+U_p) − 1 − Σ_(p∈J)U_p = O((Σ_(p∈J)p^(−3))²).
```
Hence for B(H,s) below a fixed small b>0, take finite J increasing towards the whole missing set to obtain the lower bound. If B(H,s)≥b, some missing prime is bounded by an absolute P, since the p^−3 tail tends to zero. Taking J to be that singleton gives a fixed positive lower bound, hence ≫B because B itself is bounded. Each conditional average is bounded by the supremum over the compact CRT product. For fixed H,s the box sum is continuous (uniform convergence of the local covariance product), and integers are dense by CRT, so the same lower bound holds for integer starts.

For H=W_Y and s=1, B is the full allowed-prime tail beyond Y, giving the previously proved order by the same [prime number theorem for the allowed progression](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf). The argument above does not need prime distribution to compare the error with B itself. It explains why aligning the length to selected primes above the wheel is not necessary for the lower bound.
