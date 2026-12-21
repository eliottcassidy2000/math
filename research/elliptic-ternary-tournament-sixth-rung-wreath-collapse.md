# Sixth rung: a new wreath group and the collapse from four central bits to one

The ordinary automorphism tower of the nine-point lexicographic ternary tournament, G0=C3 wr C3, has orders

81,324,432,1728,6912,221184,2337836598558720

and centers C3,C3,C2,C2,C2^2,C2^4,C2. In particular the binary central doubling ends at the sixth rung. The structural reason is that the fifth rung is a direct product of a complete group of order432 and a binary wreath group of order512.

## Extracting the fifth kernel, not just counting it

Use the 512 tuples of the [fifth-rung exact enumeration](https://github.com/eliottcassidy2000/math/blob/683a535392ce0f2276169d10c52be3117f99c1ce/research/elliptic-ternary-tournament-fifth-rung-221184.md). Denote their group under composition by R. These are automorphisms over Q of the fourth complement K4, so G5=P semidirect (R semidirect Q). Each tuple lists images of u,v,t,c,x,y in the integer encoding used there.

The following five elements generate R modulo its center (order and commutator tests below):

    a1=[1,2,4,8,16,129]
    a2=[1,2,4,8,17,128]
    a3=[1,2,4,9,16,128]
    a4=[1,2,5,8,16,128]
    e =[2,1,4,8,24,136]

Each is an involution. The four a_i commute pairwise. The four commutators z_i=[e,a_i] are independent central involutions. These statements can be checked by substituting the image tuples into each other, not by finding an arbitrary group isomorphism. Thus <a_i,z_i> has order256 and is elementary abelian: independence can also be checked by expanding the 256 products in the tuple model. Conjugation by e sends a_i to a_i z_i and fixes z_i. Since R has order512 and e is outside that subgroup, R is (C2^4 wr C2), with four Jordan blocks. Its center and commutator are both Z=<z_i>.

The Q generators x and y act on these tuples by conjugating with inner(x) and inner(y) in K4. Direct substitution gives the same action for both: fix all a_i and z_i, and send e to e z4. This is the inner automorphism by a4. The character eta:Q->C2 sending x,y to 1 is well-defined on the semidihedral presentation. Replacing each lift q by a4^eta(q) q gives a commuting copy of Q, because a4 is fixed by this action and has order2. The replacement does not change the action on P. Hence

    G5 = R x H(Q), H(Q)=P semidirect Q, |H(Q)|=432.

H(Q) is complete by the earlier self-normalizer calculation.

## Counting Aut R without a massive search

The vector V=R/Z has dimension5, with hyperplane A spanned by the a_i and last coordinate e. Identify Z with A via a_i->z_i. Squaring in R defines the quadratic map q(a,s)=s a, s in F2. Its polar bilinear map is the commutator. The span of the zero cone has a distinguished hyperplane A: the zero cone is A union {e}, and A is its unique 4-dimensional linear subspace. Any automorphism of R induces a linear map preserving q up to an automorphism of Z, so preserves A and the unique outside zero e. The induced action on A is arbitrary GL4(2) and forces the same linear action on Z. Conversely all GL4(2) act, by simultaneous changes of a and z coordinates. The kernel on V consists of arbitrary central shears V->Z, of dimension20. Therefore

    |Aut R|=2^20 |GL4(2)|=2^20*20160.

This proof generalizes to C2^d wr C2 for d>=2 with the same count 2^(d(d+1))*|GL_d(2)|.

## The sixth rung and its center

In the direct product G5=R x H(Q), R is characteristic: it is the largest normal 2-subgroup, since H(Q) has no nontrivial normal 2-subgroup (a normal 2-subgroup would commute with P and project trivially to the faithful Q action). Automorphisms preserving R induce automorphisms of H(Q), and the only mixing is a graph homomorphism H(Q)->Z(R). Since H(Q)^ab=C2^2, there are 2^8 such homomorphisms. Consequently

    |G6|=432*2^8*2^20*20160=2337836598558720.

To compute the center exactly, every automorphism central in Aut(G5) must commute with inner automorphisms, hence has form g->g f([g]) with f:G5^ab->Z. All such maps give invertible central automorphisms since Z=[R,R]. The center consists precisely of those equivariant for the full automorphism action. On G5^ab=A plus the e-line plus the two-dimensional H(Q)^ab, the GL4(2) subgroup acts naturally on A and Z and trivially on the other three directions. The only intertwiner A->Z is a scalar (commute with elementary transvections); no nonzero vector of Z is fixed by GL4(2). Thus at most one bit survives: f(a,s,h)=a. It does survive all automorphisms, since central shears and graph homomorphisms into Z act trivially on both the abelianization and Z, and Aut(H(Q)) is inner. Therefore Z(G6)=C2, generated equivalently by conjugation by e.

The genuine resource constraint here is simultaneous equivariance: the center grew to four directions, but all four must transform in the same natural GL4 module and the compatible endomorphism space has dimension one. This is a finite exact example of how an apparent doubling law is defeated by a global comparison, not by an external cutoff.

## Replaying the tuple identities

Take enc, dec, mul, inv, cj and the full list of 512 compatible tuples from the fifth-rung note. The tuple identities can be replayed with the following code, without constructing the enormous sixth group.

```python
from functools import reduce
I=(1,2,4,8,16,128)
def image(a,g):
    v,c,i,j=dec(g)
    out=0
    for k in range(3):
        if (v>>k)&1: out=mul(out,a[k])
    if c: out=mul(out,a[3])
    for _ in range(i): out=mul(out,a[4])
    if j: out=mul(out,a[5])
    return out
def compose(a,b): return tuple(image(a,g) for g in b)
A=[(1,2,4,8,16,129),(1,2,4,8,17,128),
   (1,2,4,9,16,128),(1,2,5,8,16,128)]
e=(2,1,4,8,24,136)
assert all(compose(g,g)==I for g in A+[e])
assert all(compose(a,b)==compose(b,a) for a in A for b in A)
Z=[compose(compose(compose(e,a),e),a) for a in A]
assert all(compose(z,z)==I for z in Z)
assert all(compose(z,g)==compose(g,z) for z in Z for g in A+[e]+Z)
s={I}
for a in A+Z: s|={compose(g,a) for g in s}
assert len(s)==256 and e not in s
def action(q,a): return tuple(cj(q,image(a,cj(inv[q],g))) for g in I)
for q in (16,128):
    assert all(action(q,a)==a for a in A+Z)
    assert action(q,e)==compose(e,Z[3])
```

This is an exact finite rung, not evidence of a periodic ordinary tower or an equivalence with Collatz.
