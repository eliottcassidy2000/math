# Complementary apex banks: exact cut criterion and a five-vertex obstruction beyond parity

This extends the [arc-transitive complement calculation](https://github.com/eliottcassidy2000/math/commit/f991e9fce62d2cd0a3f2824271aaf2d0dc9b6617). Let D_ij count spanning ordered two-path covers with first path ending at i and second starting at j. Write w_ij=D_ij+D_ji on unordered pairs and W=Σ_{i<j} w_ij. For a mask S, let C(S) be its undirected w-cut. The two complementary apex counts sum to 2H+C(S): endpoint contributions sum to 2H, and each two-path cover crosses from one side to the other exactly once across the two masks. The fair mean is H+W/4. Thus m complement pairs are exact iff their cut values sum to mW/2. Two pairs work iff the cut spectrum intersects its reflection about W/2.

Every w_ij is even: the quadratic mixed Boolean derivative of the one-apex path count is ±w_ij, and each path count is odd. If the mod-2 graph defined by w_ij/2 is Eulerian, all cuts are multiples of 4 and every pair mean is odd. Also W≡2 mod4 for cores of order at least two, as in the cited note. Consequently in the Eulerian case the number m of pairs is divisible by 4. On a nontrivial arc-transitive core it follows that exactly eight masks are necessary and sufficient if they must be complementary: the even weights are constant and half-weight degrees are even because n is odd; take a four-mask solution from the cited theorem and its complements.

Eulerian parity is not the only obstruction. Consider the five-vertex core with arc list
01,12,23,34,03,13,20,40,41,42.
Its symmetric weights, in order 01,02,03,04,12,13,14,23,24,34, are (10,10,6,6,10,6,6,6,6,12). Thus W=78, and the cut spectrum up to complement is {0,30,32,36,44,50}. It has odd half-weight degree at 3 and 4, so this is not the Eulerian case. Nevertheless no two cut values sum to 78. For three pairs the required sum is 117, impossible by evenness. Four pairs work: mask words 8,1,3,9 give cuts 30,32,44,50 totaling 156, with their distinct complements 23,30,28,22. Therefore the paired minimum is eight. The unrestricted minimum is four: masks 0,3,17,18 give Hamiltonian counts 15,37,43,43, averaging 34.5. Each count must be odd, so that average requires at least four masks.

Finite replay: counts for masks 0 through 31, with 1 indicating an outgoing arc from the apex, are
15 31 31 37 31 37 37 33 27 37 37 37 37 37 37 27
33 43 43 43 43 43 43 33 33 37 37 31 37 31 31 15.
For a simple replay or larger census, compute start/end path counts by subset recurrence and sum D_ij over all proper nonempty subsets giving the vertex set of the first path. The example demonstrates a spectral gap, not just a parity obstruction, in the physical repair involution.
