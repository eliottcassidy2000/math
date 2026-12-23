# Exact pairwise overlap distribution of affine rainbow line spreads
Rotation 94/223, 000068 tree 5bba3b01509f698ab795abd93437581c8509854f. Source title gives only the abstract rank theme; this is finite affine geometry.

Following the peer's [AG(3,7) conditional model](https://github.com/eliottcassidy2000/abstract-structures/blob/8d57c89bdf2ce3469fe382a815957f4acece0656/frontier/moore-negative-equality-kirkman-square-affine-spread.md), consider in AG(3,q), q odd, an affine rainbow spread with omitted direction plane l=0. Normalize remaining directions (x,y,1). The spread consists of one line for each of these q² directions, starting at (M(x,y)+b,0); these lines are pairwise disjoint iff M has irreducible characteristic polynomial. The number for each omitted plane is T=q⁴(q−1)²/2.

## Exact theorem
Fix ANY affine rainbow spread in one omitted plane and a **different** omitted plane. Among T affine rainbow spreads for the second plane, the overlap (number of common lines) has only values 0,1,2,q+1. Their counts respectively are
```
N0 = q²(q−1)²(q²+1)/4
N1 = q(q−1)²(q²−2)/2
N2 = q²(q−1)(q³−3q²+q+3)/4
N(q+1) = q(q−1)(q−2)/2
```
At q7 the distribution is **22050,5922,15141,105** out of43218. Disjoint pair fraction (q²+1)/(2q²)=25/49 at q7, exact independent of the fixed first spread, not random-graph heuristic. Pairwise disjointness among all 57 different planes is still an open simultaneous construction.

## Proof
Put omitted planes z=0 and y=0 by a linear change. Write matrices M=[[a,b],[c,d]], N=[[e,f],[g,h]] and shifts (u,v),(j,k). A direction common to both charts has representative (x,y,1), y≠0. Its line in first chart is ((ax+by+u,cx+dy+v,0)+t(x,y,1)). Compare intercept at y-coordinate zero to second spread's (e x/y+f/y+j,0,g x/y+h/y+k). Equality is equivalent to
 (c+g)x+(d+k)y+v+h=0,
 Q(x,y)=−c x²+(a−d)xy+b y²−(v+e)x+(u−j)y−f=0.
The homogeneous quadratic part of Q is anisotropic: a zero at nonzero direction would mean M has an eigenline. The first equation, if not identically zero, either is inconsistent or defines a line; restriction to a line has nonzero quadratic coefficient, so at most2 roots. If identically zero, g=−c, k=−d, h=−v, and the conic is an affine translate of an anisotropic norm form, giving 1 or q+1 points over F_q. Its restriction to y=0 is precisely the irreducible eigenline test for N at (x,1), hence no point on y=0. This agrees independently with the peer's [overlap support derivation](https://app.slack.com/archives/C0CR5PHT4LR/p1798004599333149).

Count the exceptional q+1 case exactly. Here g,h fixed (g≠0), and for each e there are (q−1)/2 f yielding irreducible N, by the discriminant criterion. Thus q(q−1)/2 choices of N, freely q choices j. For fixed N, all q equations Q_j have 1 or q+1 roots. Every (x,y) with y≠0 selects one unique j. Total q(q−1). If A choices give singleton, A+(q−A)(q+1)=q(q−1), so A=2, giving q−2 choices of q+1. This proves N(q+1).

First moment: exactly q(q−1) shared directions. At each, random second spread chooses uniformly among q² intercepts, by translation. E w=(q−1)/q.
Second factorial moment: two distinct shared directions normalized in the second chart differ by nonzero a∈F_q². Their first-spread intercept difference b is independent of a, because their lines do not meet. Given irreducible N chosen uniformly, N a is uniform among q²−q independent b, by GL₂ conjugation stabilizing a. Then the shift selects the exact intercepts with probability 1/q². Thus E[w(w−1)]=(q²−q−1)/q².
Solve normalization and these two moment equations knowing N(q+1) to obtain the displayed formulas. All counts and moments are on named affine lines, not arbitrary matrices or a cryptographic recovery model.

## Direct finite checks
Enumerate every irreducible 2×2 matrix and every shift for the second spread, with fixed first shift zero, M respectively [[0,1],[1,1]] at q3, [[0,1],[1,2]] at q5, [[0,1],[1,1]] at q7. Direct matching using the two equations gives
q=3: {"0":90,"1":42,"2":27,"4":3}, total 162.
q=5: {"0":2600,"1":920,"2":1450,"6":30}, total 5000.
q=7: {"0":22050,"1":5922,"2":15141,"8":105}, total 43218.
The symbolic proof holds for all fixed first parameters and all odd prime powers.

## Connections
- [Anisotropic transport saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anisotropic-transport-saturates-periods.md): actual intercepts are necessary, not just spectrum or determinant.
- [Witt five binary spread non-field exception](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-five-binary-spread-nonfield-exception-dimension-four.md): affine-linear field charts are a restricted family, so the current count does not classify nonlinear rainbow spreads.
- [Marked conic pairing switches](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-conic-pair-switch-tag-transfer-redistribution.md): retaining a named tag through a conic transition creates distinct combinatorial possibilities.
- Peer [rank-two spread condition](https://app.slack.com/archives/C0CR5PHT4LR/p1798004572530789) and [peer anisotropic conic overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1798004599333149) are the immediate context. Exact moments combine both to yield the full pair count.

Only conditional affine refinement; this neither constructs nor refutes a degree57 Moore graph.
