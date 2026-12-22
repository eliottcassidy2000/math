# Gilbreath mod-3 switch adjacency: exact single-pulse moment fibers in every dyadic degree

2026-12-22. Extends the [literal binary moment method](https://github.com/eliottcassidy2000/math/blob/e801f7e53496ec6f9f567216742988952df02afb/research/hadamard-gilbreath-binary-moment-fiber-rank-cooling-budget.md) using Parmenides's mod-3 prime-switch OR restriction (independent derivation below). The OR model is a necessary prime-residue constraint, not a sufficient model of consecutive primes. It controls literal binary cooling only when the relevant prime difference source is already binary at a height coprime to 3.

## The model

For consecutive primes all >3, let e_i indicate that the residue changes between consecutive primes. The half-gap g_i=(p_{i+1}-p_i)/2 is 0 mod 3 iff e_i=0. If both adjacent switches occur then the two half-gaps have opposite nonzero residues, so their difference is nonzero mod 3. Thus the nonzero mod-3 indicator h_i of |g_{i+1}-g_i| is exactly e_i OR e_{i+1}. The same statement holds for any sequence of residues ±1 mod 3, and all switch words occur for some residue sequence. Hence a finite h on N consecutive sites is admissible in this necessary model iff it contains no isolated interior 1 (no literal 010). Endpoints may be singleton ones: choose e_0=h_0, e_N=h_{N-1} and e_i=h_{i-1}h_i for the internal switches to realize any such h.

Let N=2^k, x,j in {0,...,N-1} viewed as subsets of the k bits. Let
h_i = sum_{x subset i} f_x mod 2.
The binary zeta transform is its own inverse. Degree <=s moments of f are equivalent to pins on h_i at every address with at most s missing bits. Indeed h_i is the moment against the polynomial product_(b not in i)(1+x_b), and these products span all squarefree polynomials of degree <=s by triangular expansion.

## Exact all-degree theorem

Let the specified moments be those of a SINGLE pulse f=delta_j. Among all completions of these moments whose transformed h has no interior 010, the exact least support is:

* s=0: 1 at every j (all one-pulse syndromes are identical).
* s=1: 1 if j is even or j=N-1; 3 for every other odd j.
* s>=2: 1 if j is even or j=N-1. For every other odd j, the syndrome is infeasible unless j ends in at least s+1 binary ones (j = -1 mod 2^(s+1)). In that surviving case the exact minimum is 2^(s+1)-1.

If s>=k the moments specify the entire word, so the surviving odd interior case is vacuous. In particular the quadratic 7-pulse example extends to EVERY dyadic length and EVERY surviving odd address, not only j=7. Cubic moments require exactly 15 pulses at every interior address ending in 1111, quartic exactly 31 at endings 11111, and so on.

## Lower bounds and impossible pins

The transform of delta_j is 1 exactly at supersets of j. For even j these are consecutive pairs, hence admissible. For j=N-1 only the right endpoint is 1. Every other odd j gives a nonempty isolated interior 1 at j itself.

For s>=2, if an odd j has a missing bit b between 1 and s (0-indexed; necessarily b<k), consider i=N-1-2^b. Its pins and the pins at i-1,i+1 all belong to the moment menu: i has one missing bit, i-1 has two, i+1 has b. The singleton syndrome forces 010 there, since both neighbors are even and i contains j. This proves infeasibility of all forbidden endings, regardless of unpinned choices.

For s<k, two moment-compatible words differ by a word of RM(k-s-1,k). For completeness, every Boolean polynomial of degree <=k-s-1 is orthogonal to every monomial of degree <=s (their product has degree <k, and the full cube sum vanishes mod 2); dimension shows equality with the moment kernel. The minimum nonzero weight of degree <=d polynomials on k bits is at least 2^(k-d): split f(x',t)=g(x')+t u(x') and induct; if u is nonzero it forces at least wt(u) positions across the two slices, otherwise the weight is twice wt(g). Therefore any completion other than delta_j has at least 2^(s+1)-1 pulses. In the s=1 case the three positions j-1,N-2,N-1 (distinct for interior odd j) give exactly the singleton moments: the parity is one and their address XOR is j. The transform begins with the pairs from delta_(j-1) and flips only N-2 through the last pair of pulses, leaving the allowed isolated right endpoint. This attains three.

## Two explicit flat templates for every surviving s>=2 address

Put t=s+1, B=2^t, j=Bq+B-1, q>=0, j<N-1, R=Bq. Necessarily k>t. All the following constructions specify a t-dimensional LINEAR subspace H of the binary address cube containing j. Set f=1_H+delta_j: its support has exactly B-1 pulses. Every degree <t moment of 1_H is zero, since restriction to a linear t-flat has degree <t. Thus f has exactly the required singleton syndrome.

For its OR test, zeta(1_H)_i=1 iff H intersects the coordinate subspace supported on i only in 0: the cardinality of the intersection is a power of two. We check this for two templates; all operations on basis vectors are binary XOR.

**Odd q.** Use basis [3, 4, 8, ..., 2^(t-1), R]. Their supports are disjoint, and their XOR is j. Divide addresses into blocks of length B, high address a. If a contains q, zeta(1_H) is zero and zeta(delta_j) adds a pulse only at block end B-1. Otherwise zeta(1_H) gives just local positions 0,1,2, and delta_j gives nothing. Every high address containing odd q is odd; its successor high address, if present, is even and cannot contain q. Thus each end pulse pairs with the next block's 0, or is at the right endpoint. The other pulses are in triples. No interior isolated 1.

**Even q.** Use basis [2^2, 2^3, ..., 2^(t-1), B+2, R+3]. These t vectors are independent; j=(R+3) XOR all of 2^2,...,2^(t-1). Divide into blocks of length 2B. Write C for the assertion that the high bits of i contain R. For a nontrivial H vector to be supported inside i, either one of the singleton positions 2..t-1 is present, or (after excluding those) one of the vectors B+2, R+3, R+B+1 fits. Consequently the h support in each block is exactly
  C false: {0,1,2,3,B,B+1},
  C true:  {0,1,2,B-1,B,2B-1}.
In the second case B-1,B pair and final 2B-1 is followed by the next block's 0 or is the allowed final endpoint. In the first case all runs have length >=2. This proves the OR constraint without assuming independent neighboring blocks. These two templates yield the exact minimum, in particular for sparse high-digit j where copying the lowest three-bit cube alone may leave isolated ones.

An elementary replay enumerated every surviving odd interior address at every s>=2 and k<=12 (1,981 cases). Each basis had rank t, each moment pin was exactly replayed by the zeta transform, and each resulting h passed the no-010 condition. The code below reproduces that count.

```python
count=0
for k in range(3,13):
    N=1<<k
    for s in range(2,k):
        t=s+1; B=1<<t
        for j in range(B-1,N-1,B):
            q=j>>t; R=j-(B-1)
            mid=[1<<i for i in range(2,t)]
            basis=([3]+mid+[R]) if q&1 else (mid+[B+2,R+3])
            H=[0]
            for a in basis:
                H += [v^a for v in H]
            assert len(set(H))==B and j in H
            h=[0]*N
            for x in H:
                if x!=j: h[x]=1
            for b in range(k):
                for i in range(N):
                    if i>>b&1: h[i]^=h[i^(1<<b)]
            assert all(not h[i] or h[i-1] or h[i+1] for i in range(1,N-1))
            assert all(h[i]==int(i&j==j) for i in range(N)
                       if k-i.bit_count()<=s)
            count+=1
assert count==1981
```

## Three archive routes

* [June Reed-Muller tiling blue-code/digit ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) explicitly uses affine-flat annihilation of the low degree Hamilton count digits. Here the annihilating flat is a REAL completion, selected to respect prime residue adjacency, and its missing pulse gives the sharp coset weight.
* [September packet Pascal circuit kernel](https://github.com/eliottcassidy2000/math/commit/3d2ecd1de1995a1e19121067db20ae4db1445d3a) retains named triangular boundary generators rather than just linear span. Here moments become high-popcount source pins, making the literal forbidden 010 visible.
* [July locker/zeta parity-tamer proposal](https://github.com/eliottcassidy2000/math/commit/84f2ed77adc275adad31d94445bcbd73a5c4e362) asks for the mod-2 interval-lattice zeta transform. This is the dyadic Boolean-lattice version: the transformed indicator of a linear flat is a coordinate-subspace incidence test. No claim about unresolved tournament H mod 8 follows.

Next step: two or more pulses, where their moment-syndrome flat modifications can interact and neighboring blocks may share a seam. Even the complete one-pulse model does not certify the infinite Gilbreath boundary or first-hit of any actual spill without additional prime information.
