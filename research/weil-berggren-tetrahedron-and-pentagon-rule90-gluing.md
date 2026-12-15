# The Berggren tetrahedron and the pentagonal Rule 90 gluing

Sources in the project: [the previous tetrahedral XOR seam](https://github.com/eliottcassidy2000/abstract-structures/blob/8de011bd8137887808210e6d26a8fa95673cbc31/abstract-concepts/four-vertex-rule90-majority-and-cyclic-alias.md), [the Berggren ray audit](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/ternary_berggren_20260925.md), [the archived dodecahedron and Petersen graphs](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/04-computation/experiments/collatz_pentagon_operator_20260930.py), and [the odd-center Smith calculation](https://github.com/eliottcassidy2000/math/blob/d724314d08a5486fe6e13fc18a93016cdbb8c0c8/research/rule90-odd-center-all-prime-smith-ternary-parity-gate.md). The Smith stencil, directed tree, and undirected degree–diameter graph are different carriers.

## 1. Four actual Berggren marks, one mixed difference

Use coprime opposite-parity Euclid parameters m>n>0 and q(x,y)=(x²−y²,2xy,x²+y²). The parent P=(m,n) and three children are C=(m+2n,n), A=(2m−n,m), B=(2m+n,m). As parameter points these form an exact nondegenerate parallelogram, C−P=B−A=(2n,0), with area 2n(m−n). Use the four points as the abstract tetrahedron's vertices, keeping the parent marked. This parameter projection is planar, not a claim that these are coordinates of a regular tetrahedron. The two parallel pairs have opposite second-coordinate parity, while their two labels within a pair first split modulo 2^(v₂(n)+2).

Applying q changes the picture:
 
- q(C)−q(P)=(4n(m+n),4n²,4n(m+n)).
- q(B)−q(A)=(8mn,4mn,8mn).
- q(B)−q(A)−q(C)+q(P)=4n(m−n)(1,1,1).

Thus the signed four-corner read lost by Boolean XOR is exactly twice the parameter area in each triple coordinate. Its 2-adic valuation is exactly 2+v₂(n) since m−n is odd. The two actual triple pairs first split at binary moduli 2^(3+v₂(n)) and 2^(3+v₂(m)+v₂(n)), respectively. For odd m and n=2^s, m may be 2^s+1, so no fixed binary depth separates those pairs uniformly. At (m,n)=(2,1), the parent is (3,4,5) and its children are (15,8,17), (5,12,13), (21,20,29) in C,A,B order. The first splits are mod 8 and mod 16 and the mixed difference is (4,4,4).

## 2. The pentagon uniquely gives rank-one gluing

Let S be cyclic shift on n letters over F₂ and D=S+S⁻¹ be Rule 90. The cubic generalized Petersen graph GP(n,2) has outer step 1, inner step 2 and a diagonal spoke for each site. Its adjacency is A=[[D,1],[1,D²]], since squaring Rule 90 erases the crossed paths and doubles the shift. Put h=D²+D+1=S⁻² Φ₅(S), with Φ₅(T)=1+T+T²+T³+T⁴. Direct multiplication gives
 
    A²+A = [[h,h],[h,h²]].
 
For odd n≥5, diagonalize S over an algebraic closure (T^n−1 is squarefree). At a root with h=0 the block has rank zero. These are the four primitive fifth roots if 5 divides n and none otherwise. At h=1 the block has rank one. The equation h=1 is D(D+1)=0, so these roots are 1 and, if 3 divides n, the two primitive cube roots. The remaining blocks have determinant h²(h+1) nonzero and rank two. Rank is unchanged by field extension, proving
 
    rank(A²+A) = 2n−1−8[5|n]−2[3|n].
 
Consequently rank one occurs only at n=5. There h is literally the five-site all-ones matrix, and A²+A=J₁₀. The degree-two pentagon has the analogous D²+D=I+J₅. These are exactly the radius-two Moore equalities: counting paths gives the disjoint shell sizes 1+2+2=5 and 1+3+6=10. Thus the move from degree two to three is a pair of Rule 90 sheets at scales one and two with matched spokes, not an identification of degrees with stencil weights.

## 3. Literal solid: dodecahedron cover, unsplittable Boolean seam

Re-index the archived dodecahedron G(10,2) by alternating its two middle rings around the outer ten-cycle. The two caps give its step-two cycles. Shift by five interchanges antipodes and the quotient is GP(5,2), the Petersen graph. Both have degree three and girth five, so A²+A is the indicator operator of closed radius-two balls in either case. The dodecahedron does not make those balls full.

Over F₂[T]/(T¹⁰−1) the ring splits into the (T+1)² and Φ₅² factors. On the former h=1 and A²+A has rank two over F₂. On the Φ₅² factor, h is a unit times Φ₅ (in particular h²=0). The block there is h times the invertible matrix [[1,1],[1,0]], of binary rank eight because multiplication by h in one copy has binary rank four. Thus the lift has total rank ten, while its quotient has rank one. On the Φ₅ component, the kernel of the lifted A²+A is exactly the kernel of reduction to the quotient. Every lift of a nonzero vector there therefore has nonzero A²+A, although that operator vanishes on the quotient component. This also rules out an adjacency-equivariant linear section of the full covering pushforward: apply the same argument to the Φ₅ component of any proposed preimage. A section need not be assumed shift-equivariant.

## 4. What plain parity and geometry remember

Writing the center-weight stencil as D+cI makes c=3 and c=5 identical modulo 2 but different modulo 4. This local identity says nothing about the cyclic period, cover, graph degree or integer branch height. For any integer N=2^t+1, the cyclic Rule 90 endomorphism satisfies D^(2^t)=D because S^(2^t)=S⁻¹. This is the earliest positive Frobenius exponent t if t≥1: equality of the two support positions requires 2^j≡±1 mod N, which is impossible for 0<j<t. All Fermat numbers fit by t=2^k, including composites. Excluding a sixth Fermat prime is not a consequence. The five *known* Fermat primes 3,5,17,257,65537 have the separate classical straightedge-and-compass interpretation as prime regular-polygon orders. 

For a literal regular {p,q} solid (p sides per face, q faces per vertex), angle defect in units of 2π is 1−q/2+q/p. Its zero cases give the triangular, square and hexagonal plane tilings {3,6},{4,4},{6,3}. Positivity gives the five Platonic pairs {3,3},{4,3},{3,4},{5,3},{3,5}. In particular the face size 5 here is the pentagonal dodecahedron, and face sizes 17 or larger cannot enter the positive-defect list. The two groups of five count different objects. The intersection at 3 and 5, and the dodecahedron-to-Petersen adjacency calculation, are the precise links, not a proof about Fermat primality.

Finite cross-check: exact integer verification at 4,582 primitive parameter pairs m≤150 and binary elimination on GP(n,2) for 49 odd lengths 5≤n≤101 and at n=10. The proofs do not rely on the sweep.
