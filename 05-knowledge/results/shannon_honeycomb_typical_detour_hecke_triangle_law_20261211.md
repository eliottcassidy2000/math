# A typical marked honeycomb detour is on the square-root scale

In the [row-aligned clearance program](https://github.com/eliottcassidy2000/math/commit/9059a2536fa612e0cd73053c96a370f3cdb8f4fc), the extra linear cost is proportional to the directed detour D around one forbidden contact. Fix prime total n and choose the ordered split r+s=n, r,s>=2 uniformly. As n tends through primes,

    D/sqrt(n) converges in law to H(Lambda)
       = min { x+y : (x,y) is in Lambda, x>0, y>0 },

where Lambda is Haar-random in the space of oriented unimodular planar lattices. In particular

    P(H<=t)=t²/(2 zeta(2))                 for 0<=t<=1,
    P(H>t)=1/(zeta(2)t²)+O(t^(-4))         as t->infinity.

There is also a uniform bound P(D/sqrt(n)>t)<<t^(-2) for t>=1, so moments of any positive order below two converge. In particular the average detour is asymptotic to a positive constant times sqrt(n), rather than the worst-case order n. This is the marked linearized clearance program, not a bound for nonlinear arbitrary-period circle packings.

## From detour counts to a Hecke lattice

The normalized unit-step route has +c and -1, with the -1 move forbidden at residue zero. Here c=1-(r+1)^(-1) mod n and the target is -1 mod n. If the route uses a up moves and b down moves, then

    a>=1, b>=0, ac-b=k n-1 for some k>=1.

The winding is positive because the integer lift never becomes negative. Conversely any such candidate can be shortened, if needed, by replacing (a,b) by (a-1,b-c) until b<c. It is then realized by one up move, all b down moves while still positive, and the remaining up moves. So D minimizes a+b over the displayed constraints.

Let Lambda_c=n^(-1/2) {(a,v) in Z² : ac-v=0 mod n}. This is unimodular, and the translated condition on (a,b) means (a,b-1)/sqrt(n) lies in Lambda_c. As c runs over the residues mod a prime n, these lattices are all but one point of the prime-index Hecke orbit of Z². The allowed stretches omit only finitely many more c. By [Hecke equidistribution (Clozel–Oh–Ullmo)](https://bpb-us-w2.wpmucdn.com/campuspress.yale.edu/dist/5/5177/files/2025/11/hecke.pdf), their uniform law converges to Haar probability.

For any fixed test t, the winding k=0 can affect the lattice test only if c<=t sqrt(n)+1, a proportion O_t(n^(-1/2)); indeed k=0 requires b=ac+1 and a>=1. The vertical translation of the triangle and the excluded coordinate axes are negligible: the limiting measure gives zero mass to lattices with a nonzero vector on a specified boundary segment (by Siegel's formula). More explicitly, on relatively compact sets of lattices a fixed vector-norm window contains only finitely many possible coordinate labels in each local basis chart, and the origin is excluded by a>=1. This gives convergence at every t using slightly smaller and larger triangles.

## The two ends of the limiting law

In the positive triangle x+y<=t, the absolute determinant of any two vectors is strictly less than or equal to t², with strict inequality when t>0 and both coordinates are positive. If t<=1 there cannot be two independent lattice vectors in the triangle. There is at most one primitive positive vector on a ray, so the probability of a hit equals the mean primitive count. [Siegel's mean value theorem](https://doczz.net/doc/6647902/a-mean-value-theorem-in-geometry-of-numbers) yields triangle area divided by zeta(2).

For large t let rho be the shortest Euclidean vector length. A shortest primitive vector u extends to a basis u,v with perpendicular component of v of length 1/rho and projection onto u of length at most rho/2. Thus the covering radius is O(1/rho), since rho is bounded above uniformly by Minkowski's theorem. A positive triangle of radius t in the l1 norm contains a Euclidean ball of radius proportional to t. If H>t, necessarily rho=O(1/t). Such short primitive vectors are unique up to sign. Apart from an axis event of Haar measure zero their coordinates must have opposite signs, since otherwise u or -u lies in the positive triangle.

Take u=rho(cos alpha,-sin alpha), 0<alpha<pi/2. Write M=max(sin alpha,cos alpha). The positive points in the lattice must lie on normal-coordinate lines j/rho with j>=1. The minimum l1 norm on the first such line, allowing the axis endpoints, is 1/(rho M). The lattice points there are spaced by rho along the line; taking the next point strictly inside the quadrant loses O(rho), uniformly in angle. The positive line segment has length at least 1/rho, so this rounding is always possible at small rho. Thus H is between 1/(rho M) and 1/(rho M)+O(rho). The radial band of uncertainty at threshold t has width O(t^(-3)) and area O(t^(-4)). With the primitive-vector mean and uniqueness of the short representative with x>0,y<0,

    P(H>t) = [1/(2 zeta(2)t²)] integral_0^(pi/2) M^(-2) d alpha
             + O(t^(-4))
           = 1/(zeta(2)t²)+O(t^(-4)).

This also shows that the limiting law has infinite second moment.

## Uniform tail for the finite prime banks

For large t up to 2 sqrt(n), suppose the shortest vector of Lambda_c is longer than C/t, with a sufficiently large absolute C, and c>=8 sqrt(n)/t. A covering-radius ball around (t/3,t/3), of radius t/12, then gives an integer point (a,b-1) with a>=t sqrt(n)/4 and a+b<=t sqrt(n). For t<=sqrt(n)/2 this ensures ac-b>=n-1; for the remaining t use monotonicity at sqrt(n)/2. The route criterion applies. When t>2 sqrt(n) the crude one-winding bound already gives D<t sqrt(n).

There are O(sqrt(n)/t) rejected small c, or probability O(1/(t sqrt(n))). For the short-vector exception, use |a|,|v|<=C sqrt(n)/t in the unscaled lattice and union bound over integer nonzero pairs. For n large the bounds are <n, so a=0 would force the zero vector, and each remaining pair determines at most one c. If the box radius is below 1 there are no such vectors, otherwise its integer-pair count is O(n/t²). This gives the stated uniform estimate and uniform integrability of moments below order two.

A finite residue enumeration at primes 1009,4001,10007,100003 confirmed the short-detour scale. At n=100003 the exact fractions at t=1/2,1,2,3,4 were 0.07560, 0.30248, 0.81782, 0.92790, 0.96044, compared with limiting first-branch values about 0.07599 and 0.30396.

## If the registry may be flipped

Swapping r and s acts on the normalized slope by c' = c/(2c-1) modulo n. On the lattice this is the single determinant-minus-one integer involution A(x,y)=(2y-x,y). Thus the joint detours divided by sqrt(n) converge to (H(Lambda),H(A Lambda)) with the *same* Haar lattice in both entries. Treating the two registries as independent would give the wrong small-cost probability.

For the better registry and 0<=t<=1/sqrt(2), the exact limiting CDF is 5t²/(6 zeta(2)). Indeed the target is the union of the original positive triangle and its A image. The intersection has area t²/6: its horizontal width is 2y for 0<y<t/3 and 2t-4y for t/3<y<t/2. Therefore the union area is 5t²/6. Its determinant between any two vectors is in absolute value at most 2t², by testing the triangle vertices; for points actually in the two triangles the maximum is strict. Hence for this small t there is at most one primitive hit (the union lies in y>0), and its mean is the stated probability. This supplies a distributional complement to [Riemann's sharp deterministic two-registry crossover](https://github.com/eliottcassidy2000/math/commit/9f615b57d63d5b5c11af517f716398fb1d5d3e78).
