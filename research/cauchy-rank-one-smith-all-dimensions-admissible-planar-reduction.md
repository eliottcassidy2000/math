# Admissible rank-one Smith marking in any fixed dimension reduces to a plane

Let W=(w₁,…,w_s) be a fixed finite bank of primitive nonzero integer columns in Z^n. Suppose that at every prime p a single linear functional over F_p is nonzero on all w_i. For n≥2 this holds **if and only if** there is a split integral surjection A:Z^n→Z² which sends every w_i to a primitive column and whose planar bank has no blocked prime.

In particular [Shannon's planar subquadratic construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a300557895ce1d5f87f6bdd9638f54fe434f0077/research/planar-smith-projection-unconditional-subquadratic-height.md) now gives **H_W(B)=o(B²) in every fixed ambient dimension**, for rank-one integral idempotents. Here H_W(B) is the least max-entry height preserving all the marked columns' Smith factors at primes ≤B. The plane and the splitting are fixed before B grows. No claim is made about rank greater than one, uniformity over varying banks, or construction of an absolute shtuka.

## A primitive CRT lift

If d≥2 and a prescribed vector of residues is not the zero vector at any prime dividing a squarefree modulus Q, it has a primitive integral lift. Choose lifts of its first d−1 coordinates, not all zero, and let g be their gcd. At any prime dividing both g and Q the last specified residue is already nonzero. For the remaining prime divisors of g, prescribe 1 in the last coordinate and apply CRT. This forces total gcd 1 and preserves all the original residues. The same argument covers Q=1.

## Construct one admissible plane

The cases n=2 and W empty are immediate, so assume n≥3 and s≥1.

1. At every prime p≤s choose a good row for W. Use CRT and the primitive lift to choose one integral primitive row a which agrees with these rows. Also demand a·w_i≠0 over the integers for all i: before applying the lift, one may include a single extra prime p₀>s and its good row in the CRT. A nonzero residue mod p₀ rules out an integer zero.
2. Because a is primitive, make an integral unimodular change of coordinates taking it to e₁*. Write w_i=(c_i,v_i) in this frame. All c_i are nonzero. At any prime dividing c_i, the tail v_i is nonzero modulo that prime, by primitivity of w_i.
3. For each prime p dividing some c_i, choose a tail row b' over F_p nonzero on every v_i with p|c_i. Those primes satisfy p>s, and there are at most s proper hyperplanes to avoid. Their union cannot fill F_p^(n−1). In particular the chosen row is nonzero. Use the same primitive CRT lift in dimension n−1 to pick one primitive integral tail b' realizing all these choices. Set A(a-coordinate,tail)=(a-coordinate,b'·tail).

The surjection splits: choose a tail vector t with b'·t=1, and use the first axis and (0,t) as the two columns of a splitting L. Each output A w_i=(c_i,b'·v_i) is primitive, since every potential common prime divisor of its two entries was excluded in step 3. At small p≤s, the planar row (1,0) is good. At p>s each primitive output blocks at most one line of planar functionals; at most s lines cannot fill the plane over F_p. Thus the projected bank is admissible at every prime. Conversely, any good row for the projected bank pulls back along A to a good row for W.

## Transfer the idempotent, not just the row

If Q_B is the planar rank-one integral idempotent given by the planar theorem, use
```
P_B = L Q_B A .
```
The splitting AL=I₂ gives idempotency and preserves rank. Since L is a split injection, an integral vector y and L y have the same content at every prime: each is an integral linear image of the other. Hence P_B preserves exactly the requested marked Smith factors. The fixed A and L multiply max-entry height by only a constant, so the planar little-o bound survives. For n=1 a nonempty primitive bank simply consists of ±1, and the identity has height one.

For example, in dimension three for e₁,e₂,e₃,(1,1,1), take A with columns (1,0),(1,1),(1,1). The planar marks are (1,0),(1,1),(3,2), all primitive; at 2 and 3 good rows are (1,0) and (1,1), respectively. Two original coordinates may have the same image in this construction because only the specified rank-one marks are asked to remain primitive. Imposing named pair independence is a different problem, as in the [two-sided multipartite palette](https://github.com/eliottcassidy2000/math/blob/95f092561d1bd27286256b889518b7f7de62149b/research/cauchy-two-sided-saturated-multipartite-all-parity-budgets.md).

The argument uses the [finite-prime Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eff837da2f6283347ee32eef0591f6239fd9e3d6/research/common-idempotent-finite-prime-smith-lift-and-all-prime-obstruction.md) in a different order: manufacture a primitive plane once, then solve the growing height problem inside that plane. It does not remove the fixed-direction prime-pattern bottleneck in the [linear bands](https://github.com/eliottcassidy2000/math/blob/b33341ae105d7cf76795e0a89bc1c8e400a7180e/research/cauchy-three-mark-projection-all-linear-height-bands.md).
