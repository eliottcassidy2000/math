# Four consecutive words recover the centered terminal register integrally

[Euler's five fixed-width probes](https://github.com/eliottcassidy2000/math/blob/7df16530a82777864c7938f904e72b3d69fc7a0b/research/euler-chan-pak-terminal-fixed-width-five-probe-test.md) can be reduced to four, and the replacement is uniform. Take **any** four-aligned binary label B with B+3 at the same chain width (for reduced chains one can take B=2^(n−1) at every n≥3). Read the centered counts F(B),F(B+1),F(B+2),F(B+3). In the terminal formula F(w)=aQ(w)+b floor(w/2)+c_(w mod 2), these four reads are unimodular.

The last two bits form a square, and their contribution to Q in isolation is u(1−v), where (u,v) are the next-to-last and last bits; the weight at distance one is 1. The contributions involving any fixed earlier bit are affine in (u,v). Thus
```
a = F(B+1)+F(B+2)−F(B)−F(B+3).
b = F(B+2)−F(B)−a[Q(B+2)−Q(B)].
c0 = F(B)−aQ(B)−b floor(B/2).
c1 = F(B+1)−aQ(B+1)−b floor(B/2).
```
The first mixed difference cancels the parity lane and the floor term; the second contrast has fixed parity and unit step in the floor. Therefore rank four is attained over any coefficient ring after centering, and four scalar probes are minimal for the full integral coefficient lattice. Equality on these four words forces agreement on all lengths and words.

Here the common four corners of the final two bits are sufficient, provided parity is carried through the same square. No claim is made about filling every odd Hamiltonian path count.
