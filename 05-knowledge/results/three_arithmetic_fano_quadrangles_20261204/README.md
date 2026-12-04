# Three arithmetic quadrangles, a readout for the Fano code, and the sharp 8/15 extension barrier

The new sweep connects the [March first-four-primes note](../../../04-computation/understand_2357_s90bl.py), the [September decimal/ternary clocks](../ternary_digits_20260925.md), the [October Fano–Paley information audit](../session85_arithmetic_codes_free_bits_20261028/FANO_PALEY_INFORMATION.md), and the [four-rung tournament modulo 11](../fermat_four_rung_tournament_resolvent_20261204/README.md). The known order-seven counts and Hamming locus are inherited, not new. The new pieces are their exact decoding by the four-vertex Hamiltonian counts, the glued arithmetic marks, and a sharp four-dimensional capacity bound.

## 1. These particular sets form an actual Fano plane

Let Q={4,5,3,9}, P={2,3,5,7}, and D={1,3,7,9}, in that order for membership bits. Q is the set of nonidentity fifth roots mod 11, P the first four primes, D the decimal unit residues. Their common point is 3, pair-only points are 5 (QP), 9 (QD), 7 (PD), and their private points are 4,2,1. Consequently the three membership indicators give all nonzero binary 3-vectors, once each:
    binary value   1  2  3  4  5  6  7
    integer label  4  2  5  1  9  7  3
where bit values 1,2,4 represent Q,P,D. Thus each set is an affine quadrangle l(v)=1. Their complements are the nonzero vectors of the three coordinate planes, the Fano lines {1,2,7}, {1,4,9}, {2,4,5}. The other line sets are {1,3,5}, {2,3,9}, {3,4,7}, {5,7,9}. This is forced by the labels plus the membership test; not a claim that the real-number sums on these labels implement vector addition. It is the same seven-direction incidence used by the [March Paley/Fano note](../../../agents/broadcast/archive/MSG-030-from-opus-2026-03-06-opus-2026-03-06-s4-fano-paley.md).

This transfer does not identify the multiplicative groups. D modulo 10 is cyclic of order 4; Q is the nonidentity *part* of a cyclic group of order 5, and squares rotate Q in four steps; the prime set controls phi(210)=48, introducing a factor 3 at the prime 7. The membership geometry preserves **incidence** and gives a common setting to test directional choices, but doesn't identify powers, primes, or decimal multiplication.

Orient each of the seven Fano lines as a directed triangle. Its arcs are disjoint from the other lines' arcs, and the resulting tournament is regular of outdegree 3. Each quadrangle meets six lines in a distinct single edge, missing its complementary line. Thus any prescribed orientation on one quadrangle has exactly two completions. The three quadrangles together prescribe 15 different edges (the three two-point overlaps each share an edge). They meet every Fano line: each nonzero two-dimensional subspace has some coordinate functional nonzero upon it, and that functional selects an edge. So three local boards have either no completion or a unique completion, obtained by checking the signs they demand of each line. This is one exact case where keeping shared endpoints avoids ambiguity.

## 2. A local Hamiltonian-count readout of the inherited Hamming code

Fix a Paley7 reference with the seven lines cyclic. Write x_l in F2 for an arc reversal of the whole line with normal l, relative to this reference. Let
    s = XOR over l of x_l l  in F2^3.
The [September/October code results](../session85_arithmetic_codes_free_bits_20261028/FANO_PALEY_INFORMATION.md) identify s=0 as the 16 Paley-compatible orientations, of path count 189; the other 112 have 171. The new local rule is:
    H(the quadrangle Q_l) = 3  iff  s=0 or s=l.

Proof. Each direction d in ker l, d≠0, supplies one opposite-edge matching in the four-point quadrangle, occupying the two projective lines through d other than ker l. Their normals a,b have a+b=l. Reversals of these directions have discrepancy bits delta_d=x_a+x_b. The reference quadrangle has a cyclic triangle plus a source/sink (e.g. because the line stabilizer of order 3 acts with a three-point orbit there). By the [four-vertex matching-cube theorem](../fermat_four_rung_tournament_resolvent_20261204/README.md), all match-flip settings within that discrepancy class have H=3. Reversing the three apex arcs interchanges source and sink, and toggles each of the three discrepancies. Thus delta=000 or 111 gives H=3. No other discrepancy classes do: these give 16 orientations altogether, already the total 4·2·2 for a labelled triangle and apex. Modulo the span of l, the three pairs of normals contribute the three distinct nonzero quotient vectors with coefficients delta_d. The sum vanishes exactly when the three bits agree. That is precisely s in {0,l}.

Consequence: a Paley board reads 3 at all seven probes; a damaged board has exactly one 3, identifying the unique line to reverse to repair it. This is an exact local observable of the old global code. If all three marked arithmetic boards read 3 then the completion, if it exists, is Paley. If exactly two read 3 there is no common cyclic-line completion. Keeping only “is it 3?” takes six probes in the worst case, even adaptively: a run of zeros must rule out six distinct syndrome directions. Keeping the full values 1,3,5 permits a five-probe adaptive strategy, and five is optimal. Nonadaptively even the full values still require six. The bounded certificates below distinguish this from a general code theorem.

For the actual mod-11 Paley orientation on Q from the last session, both Fano completions have H=171; s can never lie in {0,l_Q}, because Q reads 5. The last free choice reverses {1,2,7}. The visible count triples (Q,P,D) are (5,1,3) or (5,5,1). There is a unique one-line repair for each completion, and it must change exactly one edge of the protected mod-11 board. The missing line has no edge in Q but cannot repair it. In short, the literal transfer from the Q tournament to Paley7 with all six arrows preserved is impossible in the cyclic-line model. This is not a failure of extending to a regular tournament: both regular extensions exist.

## 3. A local-to-global obstruction: at most 8 of 15 Fano planes

On the nonzero vectors of F2^d choose independently a cyclic orientation on every projective line. Call a 3-dimensional linear subspace *good* if its induced line-oriented tournament is Paley7. This also means all seven of its four-point probes read 3. The following two claims separate a first obstruction from the sharp one:

**Theorem.** In dimension four at least seven of the fifteen 3-spaces are bad. This is sharp: eight good 3-spaces can coexist. In every dimension d≥4 the fraction of good 3-spaces is at most 8/15.

For the proof, define the signed based multiplication e_u e_v=(-1)^c(u,v)e_(u+v) using the arrow bit on a line, e_0 as unit and e_u²=−1 for u≠0. The associator sign is A=dc,
    A(u,v,w)=c(u,v)+c(u+v,w)+c(v,w)+c(u,v+w) in F2.
On a good 3-space A is 1 for independent triples, 0 for dependent triples. This is the signed-basis octonion test in the [September audit](../collatz_mod6_20260922_paley_fano_octonion_design.out). One can also check the reference and transport it: flipping the signs of the seven point basis units acts on line orientations by the sum of the three point bits. This image is the Hamming kernel because each point lies on three lines whose normals sum to zero; the kernel on point bits is the space of linear functions, so the image has rank four. Rephasing doesn't affect A. Hence the independent-triple test, checked on the reference, holds on every good local orientation. The replay below checks the test independently as well.

For independent u,v,w,z in a four-space, dA=0 gives the sum of five signs at
    (v,w,z), (u+v,w,z), (u,v+w,z), (u,v,w+z), (u,v,w).
If all five spanned 3-spaces were good all five signs would be 1, an impossibility over F2. The normals of these five spaces form a binary 5-circuit: in the dual basis f_1,...,f_4 they are f_1, f_1+f_2, f_2+f_3, f_3+f_4, f_4. Every 5-circuit is of this form after a change of basis, since any four of its normals form a basis. Thus the set of good plane normals must avoid zero-sum five-sets of distinct nonzero vectors. In F2^4 a 5-set summing to zero is automatically a circuit (a proper zero-sum subset would have size 1 to 4 and so would its complement, hence a part of size at most 2, impossible).

The exact finite computation has 168 such circuits; no 9-set of normals avoids all of them. There are 135 circuit-free 8-sets. They are the 15 affine hyperplanes not through zero, and the 120 sets consisting of the 7 nonzero points of a linear hyperplane plus one outside point. A concrete orientation attaining eight good planes is: number binary points 1–15, order the 35 lines lexicographically by sorted triples, orient increasing cyclic on each, then reverse the lines whose indices have bits set in hex 0x62fb1f500 (bit zero on the first line). This yields exactly the normal set {1,2,3,4,5,6,7,8}. Tests below check this certificate directly. The classification of circuit-free 8-sets is an upper bound on potential palettes; the displayed orientation suffices for sharpness. Finally every 3-space in d dimensions belongs to the same number of 4-spaces. Count the good incidences in all 4-spaces to obtain the fraction bound. This is a limitation of extending the local tournament rule, not a solution of Moore graph existence or the unrestricted tournament count problem.

## 4. What does extend to arbitrary dimensions: relative parity

If two orientation choices on all lines have the same local code status **relative to each other**, in the precise sense that their difference has zero syndrome on every 3-space, then they differ only by signs at the point basis units.

Indeed extend that line difference to g(u,v), symmetric and zero for dependent pairs. In a three-space the cocycle expression dg(u,v,w) for an independent triple evaluates the sum of four line bits. Their normals in the dual basis are f_3, f_1+f_2, f_1, f_2+f_3: exactly those taking value 1 at u+w. Thus dg=0 for every triple if all local syndromes vanish (dependent triples cancel automatically). Conversely this same identity with each possible u+w tests the full local syndrome. The operation (u,a)+(v,b)=(u+v,a+b+g(u,v)) is now commutative, associative and has exponent 2. It is a vector space extension of V by F2 and hence has a linear section (u,f(u)). This gives
    g(u,v)=f(u)+f(v)+f(u+v).
The point-sign function is unique modulo linear maps. There are 2^(2^d−1−d) relative changes, rather than independent code choices from each 3-space. This is the constructive companion of the 8/15 barrier: absolute good charts cannot all coexist, but the compatible differences of charts have a closed global description.

## 5. Replay: finite readout and four-dimensional certificate

The following uses lexicographic lines, binary dot products, exact subset path counts, and exact adaptive decision recursion. It needs no canonical graph library.

    from collections import Counter
    from itertools import combinations
    from functools import lru_cache
    from functools import reduce
    from operator import xor
    X=lambda S:reduce(xor,S,0)
    def line(n,l): return tuple(v for v in range(1,1<<n) if ((v&l).bit_count()%2)==0)
    L=[line(3,l) for l in range(1,8)]
    Q=[sum(1<<v for v in range(1,8) if v not in J) for J in L]
    def rows(lines,x,n):
        a=[0]*(1<<n)
        for i,(u,v,w) in enumerate(lines):
            if x>>i&1:v,w=w,v
            for b,c in ((u,v),(v,w),(w,u)):a[b]|=1<<c
        return a
    def hp(a,U):
        @lru_cache(None)
        def f(i,S):
            if not S:return 1
            return sum(f(j,S^(1<<j)) for j in range(1,len(a)) if (a[i]&S)>>j&1)
        return sum(f(j,U^(1<<j)) for j in range(1,len(a)) if U>>j&1)
    G=[];S=[];H=[]
    for x in range(128):
        a=rows(L,x,3)
        G.append(tuple(hp(a,U) for U in Q))
        S.append(X(k+1 for k in range(7) if (x^1)>>k&1))
        H.append(hp(a,254))
        assert all((Qh==3)==(S[-1] in (0,i+1)) for i,Qh in enumerate(G[-1]))
    assert Counter(H)=={171:112,189:16}
    assert all((H[x]==189)==(S[x]==0) for x in range(128))
    assert len(set(G))==29
    def fixed(js):
        return len({(tuple(row[j] for j in js),s) for row,s in zip(G,S)})==len({tuple(row[j] for j in js) for row in G})
    assert not any(fixed(js) for js in combinations(range(7),5))
    assert all(fixed(js) for js in combinations(range(7),6))
    @lru_cache(None)
    def depth(xs,used):
        if len({S[x] for x in xs})<2:return 0
        return 1+min(max(depth(tuple(x for x in xs if G[x][j]==v),used|1<<j) for v in (1,3,5))
                     for j in range(7) if not(used>>j&1))
    assert depth(tuple(range(128)),0)==5
    pal11={1,3,4,5,9}; lab=(None,4,2,5,1,9,7,3); Qv=(1,3,5,7)
    hit=[x for x in range(128) if all(bool(rows(L,x,3)[i]>>j&1)==((lab[j]-lab[i])%11 in pal11)
                                      for i in Qv for j in Qv if i!=j)]
    assert hit==[14,15]
    assert [(H[x],G[x][0],G[x][1],G[x][3]) for x in hit]==[(171,5,1,3),(171,5,5,1)]
    U=set(range(1,16)); circuits=[set(p) for p in combinations(U,5) if X(p)==0]
    assert len(circuits)==168 and all(any(C<=set(p) for C in circuits) for p in combinations(U,9))
    free={frozenset(p) for p in combinations(U,8) if not any(C<=set(p) for C in circuits)}
    W=[set(line(4,l)) for l in range(1,16)]
    assert len(free)==135 and free=={frozenset(U-A) for A in W}|{frozenset(A|{b}) for A in W for b in U-A}
    L4=sorted({tuple(sorted((u,v,u^v))) for u,v in combinations(U,2)})
    a=rows(L4,0x62fb1f500,4); ref=rows(L,1,3)
    def aval(a,u,v,w):
        def c(i,j):
            if i==j:return int(i!=0)
            return int(bool(i and j and not(a[i]>>j&1)))
        return c(u,v)^c(u^v,w)^c(v,w)^c(u,v^w)
    def good(a,P):
        return all(aval(a,u,v,w)==(len({u,v,w})==3 and u^v^w!=0)
                   for u in P for v in P for w in P)
    assert good(ref,range(1,8))
    assert [l for l in U if good(a,line(4,l))]==list(range(1,9))

## Survey verdict

The arithmetic labels have one exact shared structure, not a common multiplication. The Hamming readout gives a rigorous new local-to-global test and a sharp small-query result. The four-space obstruction supplies a concrete upper bound for a nested Paley/Fano construction; a next target is the optimal good-plane density in dimensions five and above, where local 8/15 optimizers must themselves overlap. The three marks also give a clean test bed for the repo's prime-certificate and exact-probe designs: label the observed interface before extrapolating a count. None of this transfers to unrestricted Chan–Pak prime heights, an all-target Collatz clock, or the degree-57 Moore constraints without additional structure.
