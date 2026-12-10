# Nineteen clocks with only one bit of suffix freedom per new prime

[Euler's two-knob 19-clock construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796944762495189) searches all powers of 2 for a suffix parameter independently at primes 383 and 479. It is enough to retain just the two adjacent parameter values **1 and 2 at each prime**. This is a tighter seed menu *modulo each new prime*, not a restriction to two total literal seeds: the physical suffix length is still one common CRT-selected nonnegative integer preserving all old clocks.

In each time class j=a+g s the two seed readouts for U=4 and U=8 jointly give every target residue with nonzero slope:
\[
\begin{array}{c|r|r|r}
p&g&\text{maximum tried depth positions}&\text{sum over all classes}\\\hline
383&7680&3243&9624678\\
479&640&3802&1045574
\end{array}
\]
Here each depth position reads both seeds. The replay uses the same next-digit derivative \(e_1(K^t-I)/p\) as in the 17-clock certificate. It checks all allowed time classes; it does not assume that zero is the only missing residue. In particular no time-phase compatibility qualification beyond the listed overlap modulus is hidden in this reduction.

## Lift the one-bit menu into a joint literal seed

Append k transitive sinks to the three-vertex source-rooted seed. Its marked state is \((1,0,4\cdot 2^k,1)\). This keeps the root deletion count and the full count unchanged and independently assigns each new vertex to either of the two ordered path bins. As in the 19-clock construction, impose \(2^k\equiv1\) to every requested old odd prime-power precision. For each of 383 and 479 choose just \(k\equiv0\) or \(1\) modulo its order of 2, namely 191 and 239, according to the regular witness. Neither of these two prime divisors divides the exponent period of any old requested odd clock: it divides neither an old prime nor its predecessor. Thus the two binary choices can be imposed independently of the old powers. Make k arbitrarily large in its CRT class. Each new p-adic slope reads the seed only modulo p, so the higher digits of 2^k do not affect whether the chosen base witness lifts.

For clarity, the dyadic clock is checked separately on formal state \(x_\infty=(1,0,0,1)\), which a sufficiently long physical suffix matches at any requested precision. At depths 32,…,47 the values mod 32 are \(17,15,29,3,25,7,5,27,1,31,13,19,9,23,21,11\); each has stride-16 first difference 32 mod 64 and second difference 0 mod 128. The characteristic polynomial splits 2-adically into one nonunit linear factor and a unit cubic: mod 2 these are X and (X+1)^3, so Hensel lifts the coprime factorization. The nonunit eigenvalue has valuation 3 from det(K)=−8, and the contracting component is negligible after the indicated burn-in for the finite difference checks (or after sufficient burn-in for any requested precision).

On the unit summand K^4 is I mod 2, and K^16 is I mod 8. Consequently the r-th stride binomial term in the scalar readout has valuation at least 3r for r≥3. After dividing by 32 and expanding binomial polynomials, its coefficients are divisible by 2 since \(v_2(r!)\le r-1\). The verified second difference is divisible by 128 and likewise gives an even normalized polynomial term. Thus each normalized stride-16 branch on the unit summand has odd linear term and even higher coefficients; it is an isometry of Z₂ onto itself. The actual sequence can use the same residue progression arbitrarily far past the contracting transient. These sixteen starting phases cover every odd residue to arbitrary precision.

After choosing the dyadic time class, use the original regular-phase certificates at all 17 old odd/other clocks, now on the same formal odd seed modulo each requested precision. Their phase tables work above every required dyadic address; at 37 the available time partition already includes modulo 16, and the other small clocks use no larger dyadic overlap. Next choose a compatible phase at 383 and select its bit from the two-parameter table; then do the same at 479. The regular witnesses refine the common time progression without changing older overlaps, by their recorded phase moduli. The final CRT on k may be performed after those two selections; choosing k sufficiently large realizes the specified dyadic seed and the two new base witnesses simultaneously. The higher odd digits are then lifted in j for that literal seed.

This keeps all 19 coverage conclusions while shrinking the new local selector alphabets from 191 and 239 to two values each. It does not make k small, and it does not select an absolute integer Hamilton-path count.
