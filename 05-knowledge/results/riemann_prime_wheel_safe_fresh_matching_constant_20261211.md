# The full prime wheel needs no extra interval of length 10d

Write X=10d, with 2310|d. If the least prime not dividing d tends to infinity, the least full shared wheel cutoff satisfies
```
limsup B/X ≤ exp(−EulerGamma).
```
This improves the [earlier bound 1+exp(−EulerGamma)](https://github.com/eliottcassidy2000/math/commit/1a84d5889e185cebc1aafa47f524d107009b00ba). Fresh finishing primes need not be larger than the entire offset interval; they only have to avoid the intended marks for the assigned offset. Any single such prime may also remove other offsets, which only helps.

## Stop greedy early

Use the same base primes dividing d and greedily assign allowed classes only at further primes through z=X/(log X)^2. The earlier normalized recurrence is unchanged, with the upper summation endpoint z. In particular its survivor estimate at z is
```
U(z) ≤ X φ(rad(d))/rad(d) · product_(p≤z, p∤d)(1−1/p) · (1+o(1))
```
when the least active prime tends to infinity. The multiplicative main factor is at most the full prime product through z: any mandatory primes above z contribute additional factors ≤1. Since log z~log X, Mertens gives U(z)≤(exp(−EulerGamma)+o(1))X/log X. The initial modulus may include one prime divisor of d above z, but not two, since z²>X>d for large X. In the asymptotic regime under discussion this prime is also below the final B for all sufficiently large X: if p|d then d/p is at least the largest forced growing primorial segment, so the largest mandatory p is o(d).

## Match each survivor to an admissible fresh prime

For an unmarked offset h, a fresh prime p can be assigned the hit n≡−h mod p unless p divides one of the eleven nonzero differences h−jd. Since every such absolute difference is at most X and p>z>sqrt(X), each difference has at most one prime divisor in the finishing bank. Thus **at most eleven primes are forbidden for each h**, regardless of what the other offsets do. Remove mandatory factors from the fresh bank. With U(z)+11 remaining primes an injective assignment always exists; greedily assigning any available compatible prime works because even at the last step at least twelve are unused before attempting the assignment. Each chosen residue avoids all target marks; CRT combines them. Include all remaining primes through B with arbitrary admissible assignments.

For any ε>0, the prime number theorem gives (exp(−EulerGamma)+ε+o(1))X/log X primes in (z,(exp(−EulerGamma)+ε)X], so this finishes the proof. As usual the result certifies that the neighboring integers can be made composite and the marks admissible, not that the marks themselves can be made prime. We do not claim the constant is sharp: using one finishing prime to cover multiple survivors might help, but is not needed above.

## Archive draws

- [Robust CRT Hall budget](https://github.com/eliottcassidy2000/math/commit/92c54c754663b2d02e08a0bb6a3bf492d5fbba86): count local incompatibilities and then solve one common assignment.
- [Fresh-prime gluing](https://github.com/eliottcassidy2000/math/commit/d5f35a011b50c2b510b730e368a2adaa530c637a): distinguish already spent primes from those available for the final repair.
- [Greedy-residue obstruction](https://github.com/eliottcassidy2000/math/commit/cea844b643e0ece4e7556aa4f8da5bd56e96451e): allow an explicit matching repair rather than assuming the initial greedy classes finish the job.
