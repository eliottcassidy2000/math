# Every fixed shift in Rule 90 has an exact dyadic parity law

The [one-cell recurrence criterion](https://github.com/eliottcassidy2000/math/blob/565d44f8fb5a03d697d35d2851ffb13ba788492a/research/rule90-one-cell-readout-minimal-polynomials-and-mixed-periods.md) and [finite optimized shift](https://github.com/eliottcassidy2000/math/commit/ad84a7b3566ace585519b573dab6cfd741eb6af5) separate the choice of odd temporal modes from repeated-root thickness. The thickness cost has a closed form for every shift, even when its odd spectrum is unknown.

Use shift S and A_s=S^s(S+S⁻¹). Write the ring size n=2^b h with h odd. Every nonzero temporal eigenvalue of A_s has Jordan thickness
```
2^b                 if s is even;
2^max(b−1,0)         if s is odd.
```
Here thickness means the largest Jordan block size for that eigenvalue after base change; several inverse spatial choices with the same eigenvalue do not add thickness.

**Proof.** On each spatial generalized eigenspace w≠0, the local algebra is the truncated power series at w of length 2^b. Evaluate f_s(X)=X^(s−1)(1+X²). For even s, differentiation produces f_s'(X)=X^(s−2)(1+X²), nonzero at every root with f_s(w)≠0. Consequently f_s(X)−f_s(w) has local order one. For odd s, put a=(s−1)/2 and factor f_s(X)=[X^a(1+X)]². The inner derivative is X^a if a is even and X^(a−1) if a is odd, nonzero at every nonzero w. Thus f_s(X)−f_s(w) has exact local order two and the chain length is the ceiling of 2^b/2. This is valid also for negative fixed shift integers, since X is invertible in every spatial branch.

**Consequences.**
1. Let H_s(m) be the minimum odd ring for every single-cell word of period dividing odd m, when it exists. Then for a≥1 the minimum at period 2^a m is 2^a H_s(m) for an even fixed s and 2^(a+1) H_s(m) for an odd fixed s. An absent odd temporal mode cannot be repaired by repeated-root thickness. The same rule applies to an individual specified recurrence of nonzero-root spectrum with highest exponent in (2^(a−1),2^a], using that spectrum's odd carrier. Necessity and sufficiency are by the one-cell operator recurrence.
2. For a single state of exact mixed period, the odd part may be an lcm of several temporal orders rather than a primitive eigenvalue, but the same dyadic multiplier holds relative to the corresponding odd state minimum. Choose one active mode and raise only its thickness to obtain the desired dyadic period; keep all the other chosen modes at thickness one.
3. If s is freely optimized over all integer shifts, the global minimum mixed-period ring is *always* 2^a times the optimized odd minimum, separately for the autonomous-state and universal-readout problems. An odd ring h identifies s and s+h; hence any optimal odd spectrum can be realized with an even representative s, so the extra cost of the odd representative is avoidable. This proof is not an assertion about bounded shifts or the single fixed shift s=1.

For example the odd minima 21 (one state at time period nine) and 63 (every nine-period word) give optimized minima 84 and 252 at period 36. These coincide with the finite gcd certificate, now with a general explanation for the factor four. For a *fixed* odd shift, as in the fifteen-state Petersen clock with s=1, the squared polynomial means an extra factor two whenever dyadic thickness is demanded and the specified odd modes are present. This does not repair the missing constant mode in the shifted Selfridge readout.
