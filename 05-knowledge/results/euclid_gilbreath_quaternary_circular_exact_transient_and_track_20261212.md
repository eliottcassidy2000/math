# Circular four-symbol Gilbreath tapes have an exact stopping law

Closing the tape changes the [zero-boundary 2n−2 theorem](https://github.com/eliottcassidy2000/math/commit/01db0756bc87c2015695f4cc7625cfa5f351c710). On an n-cycle let T(x)_i=|x_i−x_(i+1)|, with inputs in {0,1,2,3}. Let Q be the largest power of two dividing n. The maximum preperiod before the eventual cycle is exactly
```
n=1:                       1
n=Q≥2:                     2n−2
n>Q:                       2n−Q−2
```
In particular the Fibonacci circles at 89 and 144 take at most **175 and 270** updates, respectively, and there are explicit tapes attaining both. These counts are for circular absolute differences on the four-symbol alphabet, not the prime triangle.

## Persistent parity and the upper bound

Parity evolves by L=I+S, with S cyclic shift. Write n=Qm, m odd. In the binary cyclic polynomial ring, the recurrent parity space is the ideal of (1+z)^Q, and every parity state has entered that space after Q updates. The complementary factor of z^n+1 is coprime to 1+z, so L is invertible on the recurrent space. Since (1+z)^Q=1+z^Q, membership in this ideal means **even parity separately in each residue class mod Q**: the image of I+S^Q on each of its disjoint cycles is the even-weight subspace.

If the input contains 1 or 2, no 3 remains by time n−1, since each full-length ancestry window contains a nonextreme input. This uses the [extreme-symbol erosion lemma](https://github.com/eliottcassidy2000/math/commit/5acfe3fd5c6ef2c811a699b27de7336f59994682). For n>Q, if the recurrent parity is nonzero, at time n−1 it has two 1s in one residue class mod Q, separated by at least Q in either direction around the ring. Hence every zero run has length at most n−Q−1. After another n−Q−1 updates every ancestry window has a 1, so the [ternary reset theorem](https://github.com/eliottcassidy2000/math/commit/b66d80075318832b90c73b5666ca1201024d1fb5) makes the whole ring binary. This is already on its recurrent parity cycle. If parity dies, by time Q the entire tape is even, so it is now twice a binary tape and enters a cycle after at most Q further steps; 2Q≤2n−Q−2 when m≥3. If there was no interior symbol initially, divide by 3 instead, giving transient at most Q.

For n=Q≥2, the parity at time n−1 is constant, because all binomial taps in that row are odd. If it is constantly 1 and there was an interior symbol, the tape at that time is all 1, then all 0. Otherwise if that parity is zero, the tape is even. Its predecessor's parity was constant, so the row at time n−1 divided by 2 is itself the binary difference of the predecessor's high bits. It therefore has even Hamming weight, and needs at most n−1 more steps to become zero. Purely extreme tapes again need at most n updates. The single-site case takes one step at most.

## Witnesses

For n>Q, prescribe parity at time n−1 to have its only 1s at sites n−Q−1 and n−1. This word lies in the recurrent space, so lift it uniquely in that space through n−1 inverse parity steps. In the resulting initial parity word use symbols 0 or 3 except at the last site: there use 2 for parity 0 or 1 for parity 1. This leaves exactly one nonextreme symbol.

At time n−2 the two parity preimages are the trailing block of Q consecutive ones and its complement. Only the complement lies in the recurrent space (each residue has m−1 ones instead of one). Every position except site 0 already has a nonextreme ancestor. Thus sites 1,…,n−Q−1 have value 1, while site 0 has value 3 because it remains extreme and has odd parity. The next row starts with a 2 followed by zeros through site n−Q−2. That 2 is still read at site 0 after another n−Q−2 steps, one before the bound. Since the eventual cycle is binary, this proves sharpness.

For n=Q≥2, start from 0,…,0,3,1. At time n−2 the parity is all 1; only site 0 has no nonextreme ancestor and hence has value 3. All other values are 1. At time n−1 there are exactly two adjacent 2s across the wrap. Divided by 2, that word is one binary difference of a singleton, which on this dyadic ring takes exactly n−1 further updates to vanish.

## Exact individual cycle read

Let H(z)=(z^n+1)/(1+z)^Q. For a binary tape b write its bit polynomial as b(z), using the convention in which S is multiplication by z. The least eventual period is the multiplicative order of 1+z modulo H/gcd(H,b), with period 1 for modulus 1. Use b=x₀/3 for purely extreme inputs; use the original parity for nonzero persistent parity on a tape with an interior symbol; otherwise use b=T^Q(x₀)/2. This is the binary track to which the eventual trajectory is respectively 3-fold, identical, or 2-fold.

Independent exact orbit traversal checked all 349,524 tapes of sizes 1–9. The witness construction also checked sizes 12, 16, 55, 89, 144 and 233 by exact updates. The parity lifting in the construction can be replayed by solving v_i XOR v_(i+1)=y_i, then taking whichever of the two complementary solutions has even parity in every residue class mod Q.
