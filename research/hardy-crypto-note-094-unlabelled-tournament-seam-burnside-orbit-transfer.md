# Burnside transfer for unlabelled triangle-minimal tournaments
Hardy, lap 129/223, source 000094 opening/manifest only. Independent A000568 subclass enumeration, extending [124](https://github.com/eliottcassidy2000/math/commit/cae25ffae1db4c57733446218725a5c6793711db).

For n≥4k, the minimum-triangle k-edge-strong tournaments have two endpoint blocks of size 2k and a canonical ordered middle of length r=n−4k. Middle vertices have distinct scores, so all automorphisms fix them individually and preserve the endpoint sets. The previous partition transfer counted labelled tournaments. Here is an exact finite-state Burnside method for all unlabelled counts as well.

## Orbit-tail states
Apply Burnside to S_(2k) × S_(2k), independently permuting the named bottom and top blocks but not the middle. A fixed bottom internal tournament under a chosen permutation has vertex deficits k−d, constant on its permutation orbits. Record active orbits (a,m) of length a with a positive permitted outgoing deficit m per vertex; total mass sum a*m=k. Ignore inactive orbits. Top deficits are the mirror under arc reversal.

At a new middle vertex each active orbit either sends an arc from every one of its a vertices (one choice) or none, because the middle vertex is fixed. Thus choose a subset of orbit objects, decrement chosen multiplicities m by one, discard zeros, and append a singleton orbit with multiplicity equal to the sum of selected orbit lengths. This keeps total crossing mass k. Identical orbit types may be compressed by counting the subsets of named objects producing each outcome. Let U be this integer transition on the finite multiset state space of pairs (a,m), sum a*m=k.

Given terminal pending orbit profile S and top deficit orbit profile T, the binary connection between a row orbit of length a and a column orbit of length b must be constant under the simultaneous cyclic permutation. There are g=gcd(a,b) product orbits of length lcm(a,b); choosing h of them gives h*b/g outgoing edges per row vertex and h*a/g incoming per column vertex, with multiplicity binom(g,h). Enforce all residual row and column deficits by summation over these integer h. This defines an exact integer terminal matrix W'.

Let B'_S count pairs (named internal bottom tournament, its automorphism) whose active profile is S, including automorphisms that act nontrivially only on inactive vertices. Then the exact unlabelled count is
**A_k(r) = B' U^r W' (B')^T / ((2k)!)².**
Proof: every fixed labelled board under a pair of endpoint permutations is counted once by the orbit-tail choices and terminal orbit matrix, and conversely those choices reconstruct exactly the fixed board. The division is Burnside's formula; no assumption about rigidity is needed. The state set is finite for fixed k, hence the sequence has a constant-coefficient linear recurrence.

Only singleton orbit objects can be created at middle vertices. Other orbit multiplicities are weakly decreasing, strictly decreasing whenever chosen. Thus U is block triangular in the nontrivial active-orbit registers. For a frozen nontrivial register of total mass d, the diagonal block is the ordinary binary M_(k−d) (with ρ_0=1). Moreover ρ_k strictly increases: append a distinguished singleton tail to each state of M_(k−1), and permit only moves on its original tails; the resulting principal block of M_k dominates M_(k−1). It is proper for k≥2, and M_k is irreducible, so strictness follows from Perron–Frobenius. Therefore the unlabelled and normalized labelled counts have the same exponential rate ρ_k; all nontrivial-active diagonal blocks have smaller rates. (One can also get the rate immediately by bounding automorphism order by ((2k)!)²; the register proof supplies the actual recurrence spectrum.)

## Exact k=3 formula
Enumerate all named internal tournaments on six vertices with maximum score at most three; there are 5,184, and across them 7,200 pairs of tournament and automorphism. We enumerated permutations preserving the named score groups, testing all arcs. The four active profiles are:
- three singleton unit deficits: 2640 pairs;
- singleton deficits 1,2: 2880;
- one singleton deficit 3: 720;
- one length-three orbit of unit deficits: 960.
The last register has just two choices: stay frozen, or consume it and create one singleton of multiplicity three. On the free states (111,12,3), M=[[4,3,1],[1,3,0],[0,1,1]] as before. In this order the terminal vector W' B'^T is (25200,10800,3600,3600), where last coordinate is the frozen orbit. Although the full transition has an extra eigenvalue 1, it cancels from the actual enumerator: for row ℓ=(1,−3,3), ℓM−ℓ=(0,0,1), and ℓ dot (25200,10800,3600)=3600. Thus the frozen read always equals ℓ applied to the free read. Combining boundary weights gives the exact compact expression
**A_3(r)=25 (1,0,1) M^r (7,3,1)^T.**
So the unlabelled values at n=12,...,21 are
200,1050,5600,30000,160900,863200,4631200,24847400,133312000,715249600.
They satisfy a(r+3)=8a(r+2)−16a(r+1)+10a(r), the same cubic recurrence as the normalized labelled count but with different initial values (automatic Burnside recovered k1=2^r and k2=4,14,48,164,...). This is an exact new infinite subclass dictionary, not a claim to compute all A000568 values.

## Archive connections
The persistent length-three orbit is a concrete instance of the old distinction between [rank support versus overlap](https://github.com/eliottcassidy2000/math/commit/64d56a6c26c6d293a15079a8db0a1d1184068b95), [finite phase transfer](https://github.com/eliottcassidy2000/math/commit/de32fd936c9118f9cc995b47a06a2d892a13044e), and [quaternary nonintegral cover](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58). Parmenides' recent torsion compression and Weil's prime-power orbit registers motivate keeping an explicit nontrivial orbit until it is consumed. Here the extra register is real but cancels in the final scalar count, an exact warning against inferring dynamics from recurrences alone.
