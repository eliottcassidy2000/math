# The seven-clock distinguishes the two Erdős–Straus types exactly

Combine the [antipodal divisor graph](https://github.com/eliottcassidy2000/math/commit/4ef9b6866135cb9576e7005409cd2fcaf6f82e41) with the [two-target ratio chart](https://github.com/eliottcassidy2000/math/commit/3c226a51717d113d1a66873e5442396d270348c0). For prime p≡1 mod 4 set x=(p+7)/4. Count prime factors of x with multiplicity by their residues modulo 7. Write N_j for the number in class j and S=N_2+N_4.

* Type II with first denominator x occurs exactly when N_6>0, or S>0 and N_3+N_5>0, or N_3+N_5≥3.
* Type I at the same x occurs exactly when N_5>0, or N_3>0 and (N_6>0, S>0, or N_3≥3), or N_6>0 and S>0.

In the Type I condition, the alternatives in parentheses are joined by “or.” Type I means exactly one denominator is divisible by p; Type II means exactly two.

**Proof of the second rule.** The ratio chart asks whether a/x≡−p mod 7 for some divisor a of x². Since p≡4x mod 7, this is a≡3x². Passing to x²/a, the condition becomes precisely a divisor of x² congruent to 5. In primitive-root logs base 3, target 5 has log 5. A factor 5 hits it directly. Otherwise each factor 3 permits {0,1,2}, each 6 permits {0,3}, and each 2 or 4 permits {0,2,4}. A 3 and 6 reach 2+3; a 3 and a nontrivial square reach 1+4; three 3s reach 2+2+1; a 6 and a nontrivial square reach 3+2. If none of these occurs, only even steps or only {0,3} steps are available, or at most two {0,1,2} steps are available with no other nonzero steps. None reaches 5. The first rule is the signed log calculation in the earlier antipodal note.

Neither type at this anchor implies the other. In fact all four possibilities occur:
```
p     x       Type I    Type II
5     3         no        no
13    5         yes       no
17    6         yes       yes
157   41        no        yes
```
The Type-II-only case is rigid: x has every nonidentity prime-factor residue equal to 6, and at least one such factor. To see this, Type I failure means no 5, and if a 3 is present it has multiplicity at most two with neither 6 nor nontrivial squares. That cannot give Type II. If no 3 is present, Type II needs a 6, and Type I failure then forbids nontrivial squares.

Thus the two signs are not just two sufficient heuristics: the same fixed chart gives an exact separation of both directions, including the narrow Type-II-only exception. This does not settle the existence of a good first denominator at every prime.

## One-type charts give asymmetric sieve dimensions

The Type-I-only case also has an exact factor signature: all factors of x are 1, 3 or 5 modulo 7, the total number of 3s and 5s is 1 or 2, and at least one is 5. Indeed failure of Type II rules out 6 altogether and rules out a nontrivial square factor as soon as a 3 or 5 occurs. With at most two such factors, Type I then requires a 5. The converse follows from the two rules.

The two signatures give unconditional, asymmetric upper bounds among p≤X. Type-II-only allows factor primes of x in just two of the six unit classes, giving O(X/(log X)^(5/3)); Type-I-only allows three of six, giving O(X/(log X)^(3/2)) even before using the multiplicity cap. For the sieve, as in the [stacked graph calculation](https://github.com/eliottcassidy2000/math/commit/3c226a51717d113d1a66873e5442396d270348c0), at every prime ℓ∤14 exclude the class 0 modulo ℓ for p primality and additionally −7 exactly when ℓ mod 7 is outside the allowed factor classes. Those are distinct classes, and their weighted harmonic sum has sieve dimension 1+(number of forbidden unit classes)/6. A fixed-dimensional upper-bound sieve at level X^δ with δ small gives the displayed bounds; finitely many exceptional primes and the O(X^δ) small candidate p do not affect them. These are upper bounds, not asymptotics or statements about other anchors.
