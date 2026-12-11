# Intrinsic clock anchors in the bare one-vertex Rule 30 tournament

The [one-vertex delayed tower](euclid_rule30_one_vertex_delayed_tournament_20261211.md) has vertices 0,1,... and for i<j gives i->j iff B_(j-1)(i)=1, where B_t(i)=R_t(t-i). The countable *unmarked* tournament intrinsically recovers labels 0,1,2,3,5, every vertex's residue modulo 4, and the split of the 2-mod-4 class modulo 8. This is not full rigidity.

## First invariant: the unique finite nontrivial module

For a finite module, any two vertices in it must have equal B_t traces at all sufficiently large t, because every sufficiently late external vertex sees the module uniformly. Right-register traces are purely periodic, so they must be equal already at every t>=0. Vertex 0 has constant trace 1. Every other trace starts 0, and first becomes 1 at t=ceil(i/2) by the leftmost and second-leftmost physical cells. The latter is 1 at all positive times. Thus the only possible equal-trace pairs are (2s-1,2s).

Write A_t(j)=R_t(-t+j) for the left register. At t=s+k, this pair compares A_t(2k+1) with A_t(2k). The first twelve left bits suffice:
- s even: take k=1. The compared bits differ at every odd t>=3.
- s=3 mod 4: take k=4. They differ at t=7 and at every t=3 mod 4 from 11 on.
- s=1 mod 4 and s>=5: take k=5. They differ at every t=2 mod 4 from 10 on.

To verify these small tests, iterate X'=(X<<2) XOR ((X<<1) OR X), truncated to the low twelve bits, from X=1. The hexadecimal words from t=0 through 11 are 001,007,013,07b,113,77b,213,e7b,713,37b,a13,67b; the next word is 713 again. This proves the periodic continuation. The exceptional pair (1,2) is truly equal-trace: both bits toggle each step because B_t(0)=1. Thus {1,2} is the unique finite module of size at least two. Its internal arc is 1->2, so each is fixed intrinsically. Vertex 0 is independently the unique source.

## Finite outdegree reads the next clock bit

For later j, the arc 1->j records j-1 mod 2. This recognizes the odd vertices. In the induced tournament on the odd vertices, exactly two vertices have finite outdegree: 1 and 5.

To see exhaustiveness, write an odd i=2s-1. To get infinitely many outgoing arcs to odd vertices, it suffices to find one even t with B_t(i)=1, then repeat the common periodic phase at arbitrarily large times. If s is even, use t=s. If s=1 mod 4 and s>=5, use t=s+5: the left bit A_t(11) is 1 at all t=2 mod 4 from 10 on. If s=3 mod 4 and s>=7, use t=s+11: A_t(23) is 1 at all t=2 mod 4 from 18 on. The remaining s are 1 and 3. The two left-register identities can be verified by the same truncation at 24 bits, with preperiod 25 and four-state cycle 34737b,ad3a13,4b967b,f1e713. The finite low-decimal phase checks t=10,14,18,22 give A_t(11)=1 throughout, and t=18,22 give A_t(23)=1.

The low six right bits, encoded as integers, cycle through [1,7,25,47,17,55,9,63]. At even phases both bits 1 and 5 are zero, proving finite outdegree for those two odd vertices. Vertex 1 has no odd out-neighbor; vertex 5 has exactly two, 1 and 3. Thus 5 is the unique odd vertex of outdegree two, and its other out-neighbor labels 3. Now the arcs from 1 and 3 to any j>3 read respectively the low and high bit of (j-1) mod 4. The same six-bit table shows that among j>5 congruent to 2 modulo 4, the arc from 5 distinguishes j=2 and j=6 modulo 8. The forgotten earlier labels in these statements are already fixed by the graph.

The boundary-witness idea echoes the current #699 discussion: finite phases in a narrow strip distinguish otherwise identical coarse labels. The proof here is about the actual Rule 30 graph, not the prime-witness problem.
