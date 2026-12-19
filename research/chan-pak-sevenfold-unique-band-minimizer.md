# The unique sharpest sevenfold collision in each large height band

[Euler's twenty-band coefficient](https://github.com/eliottcassidy2000/math/blob/551f52ccd8321869062133a95e193eea25e6110e/research/euler-chan-pak-collision-period-twenty-leading-constant.md) has a closed rounding rule. In band m, let b be the sole integer in [−4,15] with b≡m−9 mod 20. Then for all sufficiently large m the **unique** minimizing pair is obtained from the [full carry classification](https://github.com/eliottcassidy2000/math/blob/905252b55db9e51ee2074bc57ba9b3b6762ed4f1/research/chan-pak-sevenfold-exact-convergence-exponent.md) by
```
J=(m+1−b)/10,  h=9J−1,  s=J+b,  k=9,  u=2.
```
The other middle assignment u=4 has the *same leading coefficient* but never minimizes the exact finite error.

For a competing branch the rate bound forces k=9 and b=s−J bounded. Since J is odd, b≡m−9 mod 20. Up to common positive factors the asymptotic objective is
```
f(b)=2^(b/10)(1+(9/62) 2^(−b)).
```
The sign of f(b+20)−f(b) is the sign of 3−(9/62)(1−2^(−18))2^(−b), negative exactly at integer b≤−5. Thus each residue has exactly one minimizing b, in [−4,15]. Its leading coefficient has a positive gap to every competitor in the bounded window, so it is the only minimizing b for large m. Both choices u=2,4 have identical prefix t, identical r=2^s, identical gap d, and lie in the same band. From A=2^S−2−uP, the address with u=2 is larger by 2Pr, so it wins strictly for the objective d²/v. The classification recovers only this single pair with these parameters.

The jumps of the preferred parity-locked exponent now occur at a known discrete phase, not just the continuous derivative's point of balance. This is a uniqueness statement for extremal collisions in one synchronized bank, not for the associated counts across all tournaments.
