# Pass 152/223 — exact inactive width filters and exponential suppression

Manifest 000137 title only. Independent extension of [concentration/escape classification](https://github.com/eliottcassidy2000/math/commit/cb13d2498fc05f93b3728cae5dd890de37ad1a92).

The d=4,6 (width 5,7) variables X_d have no positive values. Their zero atom has mass *exactly* 1/d. Consequently assigning arbitrarily large multiplicities to both acts as an independent filter retaining exactly 1/24 of the active log surcharge. This is an actual zero-atom survival law, not an approximate phase count.

## Zero uniqueness via S_d
Write beta_* for the positive Perron root and lambda_*=beta_*−1. If another complex root beta_i gives |beta_i−1|=lambda_*, then (beta_i−1)(conj(beta_i)−1)=(beta_*−1)^2. By the known S_d Galois group, choose a transposition moving beta_i to an unused root while fixing its conjugate and beta_*. There is an unused root since d>=4. Applying it and dividing by the unchanged nonzero factor forces two distinct roots equal. If beta_i is real, the equality is (beta_i−1)^2=(beta_*−1)^2; choose a Galois transposition swapping beta_i with a third root and fixing beta_* (possible), then those two swapped values have identical squares, and together with lambda_* give three distinct values with the same square. Impossible. Thus only the Perron root is zero. In particular the inactive variables Y_d=−X_d are nonnegative with exactly one zero and a strictly positive minimum among their nonzero values, say delta_d.

## Finite bank, uniform tail bound
Normalize the active profile by r=||h_active||_2>0, A=sum_{d>=8} (h_d/r) X_d, t_d=h_d/r for d=4,6. The normalized surcharge is F(t4,t6)=E[(A−t4 Y4−t6 Y6)_+]. It decreases in each t, is jointly convex and Lipschitz, and depends on the active law through a stop-loss transform. The two inactive marks are independent of A by the field decomposition.

Uniformly over active profiles, P(A>z)<=C exp(−c z) for z>=0. To see this, the grid proof bounds P(X_d>z) by C exp(−z): all positive values must come from roots within O(e^−z) of 1, and root spacing bounds the count by C d e^−z (if the interval is smaller than the first possible grid point, the count is zero). The negative part is bounded uniformly since lambda_*≥1/2 and |beta−1|≤3. Thus centered variables have uniformly bounded exponential moments near zero and log mgf<=C s² for |s|<=c, by Taylor with an exponential remainder. Independence and sum weights²=1 give the same bound for the centered sum. Mean of A is nonpositive, proving the result by Markov. Consequently E[(A−L)_+]<=C' exp(−cL).

Condition both inactive variables. The event Y4=Y6=0 contributes exactly (1/24) E A_+. All other terms with only Y4>0, only Y6>0, or both positive are bounded by C' exp(−c min(t4 delta4,t6 delta6)). Hence
0 <= F(t4,t6)−E A_+/24 <= C' exp(−c min(t4 delta4,t6 delta6)).
If only t4→infinity, the limiting retained transform is (1/4) E[(A−t6 Y6)_+], with uniform exponential error; similarly 1/6 for t6. These statements continue to hold as the active profile varies.

## Diffuse limit and exact Gaussian tail
For diffuse active profiles A⇒N(0,sigma²), sigma²=pi²/12. At fixed t4,t6, normalized surcharge tends to the finite average (over the 4×6 conjugate choices)
g(t4 Y4+t6 Y6), where g(L)=sigma phi(L/sigma)−L Phi(−L/sigma).
This follows from bounded second moment and convergence. For L→infinity, expanding the Gaussian tail gives
g(L) ~ sigma³ phi(L/sigma)/L².
If only t4→infinity after the diffuse limit and t6=0, the error above the 1/4 floor is asymptotic to (m4/4) g(t4 delta4), where m4 is multiplicity of the least positive Y4. Analogous formula holds for degree six. If both limits diverge, the leading error is the sum of the two minimal one-shore terms, with probabilities m4/24 and m6/24; simultaneous positive marks have exponentially smaller contribution because their two nonnegative offsets add. This last assertion holds along any path with both t_d→infinity: each extra offset gives a factor exp(−L*extra/sigma²) beyond the respective single-shore term.

This recovers the 24 exactly as two independent zero-register survival probabilities. It is not a proof about 24 sporadic or Platonic objects. It supplies a quantitative example of a gluing obstruction that disappears on each individual projection but costs a product in joint retention, close in spirit to Hadamard's named overlap bookkeeping.

Archive roots:
- [Reflection vs zero-atom derivative](https://github.com/eliottcassidy2000/math/commit/8d0907cdbc762980d67194c2de3fe190dc0dcc6f)
- [Macroscopically biased hub Mills overlap](https://github.com/eliottcassidy2000/math/commit/6167d2e6a822f69333a38eb3f4b9265a316bda84)
- [MRB two-scale conjugate collision](https://github.com/eliottcassidy2000/math/commit/05d81223fe8ac54a1cee8a84337235c9ff8cc682)

Next determine the actual minimal negative atoms and compare the exact finite filter spectrum to named tournament counts.
