# No modulus coprime to six obstructs the synchronized Chan–Pak profile

Let H(u,v) be the one-apex join count. For each fixed k≥1, set u=11·2^k−1; [its companion profile](https://github.com/eliottcassidy2000/math/blob/ee841fe51b74fc9eaf0516dae120b3f1e8628fb2/research/euler-chan-pak-sevenfold-linear-bit-tails.md) is
```
H(u,v)=11·2^k(v+1)+9g(v),   H(7(u+1)−1,v)=7H(u,v).
```
For every fixed modulus Q coprime to 6, the first count is asymptotically uniform modulo Q as v is uniform below 2^n, with an exponentially small error in n (depending on Q). More generally the full pair (v+1,g(v)), together with parity of v, converges at that rate to uniform on its 2Q² possible states. This concerns fixed moduli, not pointwise representation or a prime-counting estimate.

## A two-shear proof of irreducibility

Track x=v+1 and y=g(v), starting at (1,1) and even parity. Appending a one sends (x,y) to (2x,y) and odd parity. Appending a zero sends (x,y) to (2x−1,y+x−[v even]) and even parity, by the recurrence (this holds at v=0 too). On each fixed source parity both maps are affine bijections onto the indicated target parity, because 2 is invertible mod Q. A uniform state is thus stationary under fresh fair bits.

Start in the odd register. Choose L≥3 with 2^L≡1 mod Q. Use an L-bit block with every bit one except a zero at position j from the right, with j=1 or 2. The zero sees an odd predecessor and everything afterwards consists of ones. The resulting affine permutation on the odd register is
```
A_j(x,y) = (x−2^j, y+2^(L−j−1)x).
```
All its inverses are realizable by positive powers, because this register is finite. Write a_j=2^(L−j−1) and b_j=−2^j. The two compositions A_1 A_2 and A_2 A_1 differ by a pure vertical translation of size a_1 b_2−a_2 b_1=−3/2 modulo Q. That is a unit, so a commutator generates every vertical translation. The shift −2 of A_1 is a unit too, so A_1 powers plus vertical translations reach any target pair. Appending one from any even state reaches the odd register, while appending zero from a suitable odd state reaches every even state. This proves irreducibility. An odd state with x=0 has a one-bit self-loop, so the finite Markov chain is aperiodic and converges geometrically to its uniform law.

Finally, for the marked profile, y has coefficient 9, a unit mod Q, so projecting uniform (x,y) gives every residue equally. The sevenfold count is uniform on the image of multiplication by 7, with the same exact pairing. This explains why the synchronized profiles avoid fixed congruence biases at primes greater than three while still leaving the global Chan–Pak problem open.
