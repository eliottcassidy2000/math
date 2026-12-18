# Grouped chord-square reports at the critical Dickman boundary

Use [Erdős's exact-modulus grouped fault model](https://github.com/eliottcassidy2000/math/blob/f9b1571839db9b55a989693fec09ea5e83a61be1/research/erdos-square-read-grouped-faults-dickman-constant.md). Here m=p^e with fixed odd p, L=log m, b=2t+s, and distinct modulus a costs a for j² mod a. Copies of the same modulus fail together. We fill part of the A=1 boundary. Assume log b/log L→1 and b log L/L→∞. Let z be the positive solution of z exp(z)=b log L/L, and set B=L exp(z)=b log L/z. Then the optimum is
```
S = (1/2+o(1)) b B = (1/2+o(1)) b² log L / W(b log L/L).
```
For b∼cL, c>0, this becomes S∼b² log L/(2 log log L). The cost ratio to independently faulty copies tends to infinity, since their sharp cost is asymptotic to 4bL and B/L→∞.

## One uniform count instead of a fixed Dickman parameter

For any fixed d,t>0 and y=dL, x=tB, we have x/y→∞, log x/log L→1, and x<y². Every modulus ≤x with a prime factor >y has a unique such prime. Count it by its cofactor:
```
N_y(x) = Σ_{1≤k≤x/y} (π(x/k)−π(y))
       ∼ x log(x/y)/log L ∼ t b .
```
Indeed log(x/k)=(1+o(1))log L uniformly, and the PNT error is uniform since all arguments lie above y→∞. The subtracted terms contribute O(x/log L), negligible against the harmonic sum log(x/y)→∞. By inversion, for each fixed u>0 the floor(ub)-th such modulus is asymptotic to uB. Monotonicity and Riemann sums justify summing the cheapest floor(ub) moduli: total ∼u²bB/2.

## Lower bound: one incompatible pair

Take Q=lcm(1,…,floor(L/4)). The offsets 0,Q lie in the allowed range, have different gcd labels, and agree at every divisor of Q. As in Erdős's proof the number of L/4-smooth moduli through x that fail to divide Q is O(x/sqrt(L)); at x=tB this is o(b). Thus at most (t+o(1))b moduli ≤tB distinguish this pair. The robust bank must buy at least b+1 distinguishing moduli. A lower Riemann sum gives (1/2−o(1))bB.

## Upper bound: large primes seen through cheap cofactors

Buy the cheapest ceil((1+ε)b) moduli having a prime factor >L, for fixed ε>0. They all lie below (1+2ε)B eventually, and cost asymptotically (1+ε)² bB/2. A nonzero difference of input squares is <m², so has at most 2L/log L distinct prime factors larger than L. Each accounts for at most (1+2ε)B/L bought moduli dividing the difference. Hence there are uniformly O(B/log L)=O(b/z)=o(b) collisions on every distinct pair. The bank then has more than b differing reports and works even for reading the whole input, not just its gcd label. Let ε decrease to zero.

The result still leaves the bounded critical parameter b log L/L unresolved in the grouped model. It uses part of the archive's capped-LCM collision method, but the exact modulus cofactor count is new to this transition. Compare [individual-report slope](https://github.com/eliottcassidy2000/abstract-structures/blob/c4549ea4513cc3b5bcfb0f337fe4dbbf5ad7cf43/concepts/exact-vs-noisy-traces/square-read-bank-supercritical-fault-slope.md); this is a theorem about a finite arithmetic readout family, not Collatz descent.
