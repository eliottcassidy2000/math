# One finite read protects all auxiliary depths at once

[Euler’s exact one-auxiliary ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/166b71cba27694165473c26684bb445776c11873) removes marker-square restrictions at fixed visible depth, but its ordered multiple insertion spends each earlier exponent bound before choosing the next prime. This cost is avoidable. A single fresh modulus protects arbitrarily many auxiliary primes and **all independent depths**, while letting each auxiliary prime have arbitrary prescribed reduced residue classes at every existing probe.

## Joint collisions really are stronger than separate tests

Take D={67,87}, both 3 mod 4. All integer side quotients in the one-prime ledger are absent: both (d′−1)/(2d) and (2d+1)/d′ are nonintegral for every ordered pair in D². So every individual auxiliary prime coprime to D works. Nonetheless 5 and 13 jointly create the literal collision
```
13·67 = 2·5·87+1 = 871.
```
Thus checking the two primes independently does not solve the multi-prime problem, even when the separate ledgers are empty at every depth.

## A common finite separator, with arbitrary marker signs

Fix a finite collision-free visible list D (meaning D∩(2D+1)=∅), and let B include every existing probe modulus on the auxiliary primes. Include 4 in B, and require the auxiliary classes there to be compatible with b≡1 mod 4. Set
```
Δ = ∏_{d,d′∈D} (d′−2d−1).
```
All factors are nonzero. Choose a fresh prime ℓ not dividing BΔ. Then D and 2D+1 are disjoint **modulo ℓ**. Now pick each new auxiliary prime b_i in its prescribed reduced class modulo B and in the single additional class b_i≡1 mod ℓ. CRT and Dirichlet allow arbitrarily many distinct such primes, large enough for the input construction, no matter how their old marker signs were specified.

For arbitrary nonnegative exponent vectors, every auxiliary product c≡1 mod ℓ. Thus any mixed collision c′d′=2cd+1 would reduce to d′=2d+1 mod ℓ, impossible. Distinct auxiliary products multiplying the same or different visible address remain distinct by their external prime valuations: the b_i are chosen outside every prime factor of D. Consequently the exact number of named successful rows at depth vector f is
```
2 |D| ∏_i(f_i+1).
```
The **same fixed bank** works for every later depth vector. For D={67,87}, ℓ=7 suffices: the visible residues are {3,4} and the companion residues are {0,2}. The conflicting pair 5,13 simply does not obey the shared separator.

One can select the separator prime without scanning to the greatest visible integer. For n=|D| and M=max D, \(\log|\Delta|\le n^2\log(2M+1)\). The usual Chebyshev lower bound for the log of a primorial gives an available ℓ of size \(O(1+\log B+n^2\log(2M+1))\). A less economical but fully explicit choice is any prime divisor of \(1+B|\Delta|\). No bound on the auxiliary exponents enters either choice.

This extends without change to a finite set of integer affine readouts already disjoint on D: use the product of their nonzero cross-differences in place of Δ. Only the two Erdős–Straus identities give genuine rows here. The argument trades the **unbounded visible-depth** guarantee of [quadratic markers](https://github.com/eliottcassidy2000/math/commit/089a00c4a65aca1452a99c4ccd8b99accf3c2f32) for an arbitrary auxiliary marker signature and fixed visible depth, with no ordered size cascade.

For actual inputs, the identities require the chosen products to divide (P+1)/2. If p is being built by the signed Dickson tuple, choose every b_i large enough to avoid all old supports and exceed all missed residuals plus one. Prescribing its valuation in (P+1)/2 still makes each old cofactor numerator a nonzero a−1 modulo b_i. The counting and collision arguments are unconditional; infinitely many such prescribed prime inputs still assume Dickson.

Archive transfers: [ternary Golay global sign](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) warns that separate local freedoms need not coexist; [signed Cauchy overlap](https://github.com/eliottcassidy2000/math/commit/532a54c19abd07e3e0506268b98fdee72095614b) suggests preserving cross-relations before counting; [two-step toric Tor recurrence](https://github.com/eliottcassidy2000/math/commit/9668ddb10d9d64644f3d85b8d3b8a89888bab6f2) illustrates why a shared invariant can remove the need to truncate the number of later steps.
