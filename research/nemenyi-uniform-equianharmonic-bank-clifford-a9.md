# Uniform equianharmonic banks: anticommutator lifting and a nine-plane A9 orbit

2026-12-23. Extends the [binary uniform quadratic five-deck theorem](https://github.com/eliottcassidy2000/math/commit/60fc082a67984f078018cecf68832af02a7d00f7) beyond the fifth leg. The new bank restriction is that EVERY four-card has split quadratic cross-ratio type; it is much stronger than ordinary pairwise complementarity.

## Exact all-card reduction

Write n=2m, E=F4, omega²+omega+1=0. Normalize four planes to infinity, 0, I, T=omega I, graph notation for finite slopes. A further slope has form R_i=omega²(I+N_i), with N_i E-semilinear and N_i²=0, by the five-card theorem.

A family of k such further slopes is a uniform bank (all four-cards have minimal polynomial x²+x+1) if and only if

    N_i N_j + N_j N_i = I    for every i≠j.

Indeed (R_i)^(-1)R_j=(I+N_i)(I+N_j)=C and C^(-1)=(I+N_j)(I+N_i), since both factors involutive. The quadratic equation C+C^(-1)=I is exactly the displayed identity. Necessity follows by retaining 0,∞,R_i,R_j.

For sufficiency, first note all ratios A^(-1)B of two distinct nonzero slopes have the quadratic type, by the five-card theorem and the identities. In particular all differences are invertible. For three distinct nonzero slopes A,B,C normalize A to I by left multiplication. The normalized B',C' and B'^(-1)C' all have the quadratic type, which by the five-card theorem or the relations B'^3=C'^3=(B'C')²=I implies that (B'+I)^(-1)(C'+I) has the same type. Thus every triple of finite slopes has quadratic normalized difference ratio: not just those containing zero. These are precisely the four-cards containing infinity.

Now take four finite slopes A,B,C,D. Put X=B+A, Y=C+A, Z=D+A. For the chart sending A to horizontal and B to vertical, the transformed graph of M is g(M)=(M+A)(M+B)^(-1). Since P=X^(-1)Y has P²+P+I=0, we have

    g(C)=Y(Y+X)^(-1)=X P(P+I)^(-1)X^(-1)=X Y^(-1);

and likewise g(D)=X Z^(-1). Thus g(C)^(-1)g(D)=Y Z^(-1), similar to or the inverse of the quadratic difference ratio for A,C,D. All four finite cards satisfy the same condition. This proves sufficiency, not just a rank criterion.

## Logarithmic upper bound

If k≥2, the two square-zero operators N_1,N_2 with anticommutator I give a complementary decomposition im N_1 ⊕ im N_2=V: for any v write v=N_1N_2v+N_2N_1v, intersection zero since both annihilate it and their anticommutator is I. Each semilinear map interchanges the two image spaces bijectively, so m is even and each N_i has E-rank m/2.

More generally choose any even 2h≤k. Over F2 their bilinear anticommutator matrix is the alternating matrix with off-diagonal entries 1, nonsingular in even order. They give a representation of the Clifford algebra of the quadratic form Q(a)=sum_{i<j} a_i a_j. To see the dimension divisibility directly, extend scalars to an algebraic closure of F2; a nonsingular quadratic form in even dimension splits into hyperbolic pairs (successively find a nonzero isotropic vector in each plane, choose partner with polar form 1, then adjust its self-value). Thus suitable linear combinations E_i,F_i of the N_j have squares zero, E_iF_i+F_iE_i=I, and all other pairs commute. Each pair splits the module into two equal-dimensional summands interchanged by E_i,F_i; the remaining pairs commute and restrict to each summand. Induction shows 2^h divides n.

Consequently

    k ≤ 2 v2(n)+1, and if n≡2 mod4 then k≤1.

In particular at n=4 there can be at most five further legs, or NINE planes total. This is a bound for the uniform-deck family, not all partial spreads. Existence/equality at arbitrary larger dimensions is open in this note.

## Dimension-four exact equality, three extensions and A9

Fix T with binary columns (2,3,8,12); in row-major integer masks it is 51250. There are exactly sixteen allowed fifth marks, by the previous theorem. Form the graph with adjacency iff (R_i)^(-1)R_j satisfies x²+x+1. The exact graph is

    3 K5 + K1.

The isolated mark is R=T² (mask 19475); the three K5 banks are (row-major binary masks)

    5705,19547,24083,39544,53866
    10158,19615,28435,43917,58300
    13812,19671,32019,47590,61893.

Every bank gives a nine-plane uniform configuration. All 3×126=378 four-card checks independently passed. Each noncommuting fifth leg has exactly one such nine-plane extension. Exhaustive replay uses only 16×15/2=120 pair checks, after obtaining the 16 marks either by the square-zero classification or the full four-square census. Three connected components of size five each have all ten edges, and one component is isolated.

The stabilizer of the ordered quartet is GL2(F4), of order 180. It acts transitively on the fifteen nonzero-rank marks, hence on the three nine-plane extensions (each nonzero-rank mark belongs to exactly one). All unordered nine-plane configurations of this type therefore form one GL8(2)-orbit.

Let G=GL8(2). There are |G|/180 ordered quartets of the split quadratic type, each in three nine-sets. A nine-set contains 9·8·7·6=3024 ordered quartets, so the number of nine-sets is |G|/181440. The stabilizer has order 181440=9!/2.

Its action on nine planes is faithful. To see this, any element fixing all planes individually fixes the first four, hence is E-linear. Choose N_1,N_2 in the clique, above complementary image lines. In a basis of these lines, the maps are [[0,σ],[0,0]] and [[0,0],[σ,0]], with σ coordinate Frobenius (choose e,f satisfying N_1 f=e,N_2 e=f). Their common E-linear centralizer is diag(a,a²), a in E^*. A third N_3 anticommuting to I with both is necessarily [[bσ,σ],[σ,b²σ]]; its square-zero equation forces b b²=1, so b≠0. Commuting with that diagonal block forces a=a², hence a=1. The kernel is trivial. Therefore the nine-set stabilizer embeds as an index-two subgroup of S9, necessarily A9.

This is a literal alternating-group jump from the earlier dimension-three A5 terminal branch to a nine-plane A9 maximizer at dimension four (the underlying question is different: uniform rather than unrestricted extension). At n=4 the cyclic fifth mark is terminal ONLY for uniform extension; it still has 672 unrestricted sixth legs.

## Replay

    I=33825; T=51250
    Q(M)=(M*M + M + I == 0)       # binary matrix arithmetic
    R=[M for M in Mat4(F2) if Q(M) and Q(inv(T)*M)]
    graph=[(M,N) for each distinct unordered pair in R if Q(inv(M)*N)]
    assert component sizes [1,5,5,5] and edges=30
    for component of size 5:
      P=[zero,infinity,I,T]+component
      for four distinct slopes A,B,C,D:
        g(M)=(M+A)*inv(M+B)       # finite A,B
        # A=infinity: g(M)=inv(M+B)
        # B=infinity: g(M)=M+A
        # M=infinity with A,B finite: g(M)=I
        assert Q(inv(g(C))*g(D))

For pairwise distinct slopes the graph formulas have invertible denominators. The three examples are stored as masks above, so a full matrix scan is not needed to verify existence.

## Cross-links

- [HYP-2707 tournament quadratic Clifford layer](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/hypotheses/HYP-2707-tournament-clifford-magic-hierarchy.md): the anticommutator form now measures exact complementary bank capacity, not triangle parity. No claim on the conjectural hierarchy.
- [June categorical tensor parity splitting](https://github.com/eliottcassidy2000/math/commit/0420aeeb4bd1f2af6c767250f196a86018cff013): a local rectangle removes a shared corner; here the finite-four-card cancellation turns the entire bank into a pairwise anticommutator test.
- [Tetrahedral four-view deck spectrum](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/gauss_tetrahedral_cover_deck_spectrum_20261211.md): orbit size and actual deck group rather than coarse count; the new group is A9.
- Compare [the d3 A5 terminal theorem](https://github.com/eliottcassidy2000/math/commit/dcccd9c26238a72b2264f670bc48f3aa0b9af297), [the independent 48-site Moore comparison](https://github.com/eliottcassidy2000/math/commit/734949fbc23a55bdae629ec7b02af59647c318da), and the all-field [equianharmonic five-card classification](https://github.com/eliottcassidy2000/math/commit/d6b2813e2192e4cf270cef8de53c6430463dd635). The square-zero Clifford mechanism is a special structured fiber and does not contradict the peers' general fixed-deck wildness or uniform unrestricted extension laws.


## The 1440 parity fiber follows from the nine-bank uniqueness

Every noncyclic split quadratic five-set in dimension four extends to a unique uniform nine-set (choose any ordered quartet and its fifth mark; if that mark were cyclic, it could not have a sixth. Conversely the noncyclic class gives rank one). Any ambient automorphism of the five-set preserves the uniform four-card condition and therefore preserves its unique extension. Conversely any automorphism of the nine-set preserving the chosen five-subset preserves the five-set. Hence its full stabilizer is exactly the setwise stabilizer of a 5+4 partition in A9:

    (S5 × S4) ∩ A9
    = {(g,h): sign(g)=sign(h)}, of order (120·24)/2 = 1440.

The kernel on the five marked planes is A4 on the complementary four, order 12, and the quotient is S5. This independently explains the exact binary stabilizer and its parity fiber-product structure from the geometric nine-plane extension, complementary to the integral Hurwitz-unit derivation. It does not require lifting the nine-plane object integrally.
