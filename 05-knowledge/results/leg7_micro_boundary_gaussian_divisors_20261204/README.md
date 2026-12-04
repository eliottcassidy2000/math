# Leg 7 is a first boundary, not a global prohibition

The first primitive triples on the branch T(t)=(t,(t²−1)/2,(t²+1)/2) are (3,4,5),(5,12,13),(7,24,25), where t is odd and at least 3. The list (3,5,7) is not a Pythagorean triple.

## 1. Three exact senses of the first boundary

* The diameter-two Moore spectral gate is t|15, with candidate degree (t²+3)/4, as in the [split projector note](../moore_leg15_cube_gate_split_projector_20261204/README.md). Thus t=7 is the first rejection; 7,9,11,13 fail; 15 remains open; all odd t≥17 fail. No construction or nonexistence at 57 follows.
* The [complementary rotation](../pythagorean_handoff_split_rotation_20261204/README.md) sends a right triangle (a,b,c) to its double-angle triangle (|a²−b²|,2ab,c²). The gap from its even leg to hypotenuse is (a−b)². For an input T(t), consecutive legs occur only for t=3, so (3,4,5)→(7,24,25) is the only nondegenerate in-branch doubling. Later square hypotenuses do exist: t²−2c_parent²=−1 gives t=7,41,239,... (hypotenuses 25,841,28561,...). The boundary says the original branch stops feeding itself under doubling, not that no external parent can feed it.
* The hypotenuse 25 is the first repeated prime factor in the branch, since the two preceding hypotenuses are prime. It is the first p² case, not one of the balanced proper-divisor shapes p,p³,p²qr. In the old notation F(25)=1, S(25)=1, U(25)=1, so F−S−U=−1.

## 2. A global obstruction that really does follow: no cube hypotenuse

On this branch put gamma=(t+i)/(1+i) in the Gaussian integers. Its norm is (t²+1)/2, which is odd. Gamma and its conjugate are coprime: a common Gaussian prime would divide t+i and t−i, hence 2i, impossible for odd norm. If the norm were a cube, unique factorization and this coprimeness force gamma=(u+iv)³, after absorbing the Gaussian unit into a cube. Taking the imaginary coefficient of (1+i)(u+iv)³=t+i gives

    1 = (u−v)(u²+4uv+v²).

Set u−v=s=±1. The second factor becomes 6v(v+s)+1, so it cannot be −1. Accordingly s=1, and v=0 or −1, yielding only t=±1. Thus the p³ shape, and indeed every nontrivial cube, is absent as a hypotenuse in this particular geometry.

The p²qr shape is delayed but not blocked. The first example is t=157, giving (157,12324,12325) and 12325=5²·17·29. To prove minimality, every prime factor of the primitive hypotenuse is 1 mod 4. The smallest possible p²qr is 5²·13·17, requiring t≥107. For t≤157, the repeated prime must be 5, since the least choice with another repeated prime is 13²·5·17=14365>12325. Thus t²=−1 mod 25, with t odd, gives just 107,143,157 within bounds. Their hypotenuses are 25·229, 25·409, 25·17·29, and 229 and 409 are prime. This merges the proper-divisor classification with actual primitive right triangles, not just shared counts.

## 3. Why the square-sum boundary is exactly 24→25

In Q_24, vertex 18 has degree one and must be an endpoint. Its neighbor 7 is therefore internal (or the path stops at length two). The degree-two vertices 9,16,20,11,22,23 are internal except possibly for the as-yet-unidentified second endpoint. A direct endpoint-safe proof is given below by an exact recurrence. The door that changes at 25 is explicit: the new vertex has only neighbors 11 and 24, and 11 is no longer degree two. A path at 25 is

    2,23,13,12,24,25,11,14,22,3,1,8,17,19,6,10,15,21,4,5,20,16,9,7,18.

Exact replay (Python): start at the forced endpoint 18 and recursively append an unused square-sum neighbor. Every Hamiltonian path could be reversed to start there.

    from math import isqrt
    def search(n):
        adj = {x: [y for y in range(1,n+1)
                   if x != y and isqrt(x+y)**2 == x+y]
               for x in range(1,n+1)}
        def visit(x, used):
            if len(used)==n: return True
            return any(visit(y,used|{y}) for y in adj[x] if y not in used)
        assert adj[18]==[7]
        return visit(18,{18})
    assert [search(n) for n in (23,24,25)] == [True,False,True]

[Gerbicz's report in A090461](https://oeis.org/A090461) is the separate result that every n≥25 has a path.

## 4. The tournament analogue remains bounded by what it proves

[Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) ask whether every odd path count except 7 and 21 occurs. These are counts, unlike the vertex indices in the square-sum filtration. Nor can the Moore trace establish the tournament spectrum. For a concrete check beyond that point, start with the transitive spine 1→…→7 and a vertex x beaten by 3,4,7 and beating 1,2,5,6. A spanning path is increasing on each side of x. The internal cases according to the last spine vertex before x have counts 3,7,51, and x at either end contributes 2 more, giving 63. For last vertex 3, of the four choices for 1 and 2 only assigning both to the left fails. For last 4, of the eight choices for 1,2,3 only having 3 first on the right fails. For last 7, the minimum on the right can be 1,2,5,6, giving 32+16+2+1. So the first two missing counts on the 7·3^k rail do not extend even one more step.
