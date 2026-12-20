# The rational-detuning spread law has only six resonances

Let b/c approach p/q, with p,q coprime and fixed integer detuning d=qb-pc along a sequence of growing shores. In the shared omission host, the limiting fraction needing spread three is 1/2 plus the following corrections (add rows when parameters coincide):

    d=0         : -1/(6pq)
    d=-p or q   : +1/(6pq) at each of these two values
    d=q-p       : -1/(12pq)
    d=-(p+q)    : -1/(12q(p+q))
    d= p+q      : -1/(12p(p+q))
    otherwise   : 0.

For p=q=1, the two zero-detuning rows add and the table gives the known near-square limits. At 1:2, for example, detunings -3,-1,0,1,2,3 give respectively 35/72, 7/12, 5/12, 11/24, 7/12, 17/36, and every other detuning gives 1/2. This extends the [exact-ray result](https://github.com/eliottcassidy2000/math/blob/8238106a19d50901569efec5115765f058e50477/research/hadamard-erdos-fixed-rational-aspect-spread-density.md) and evaluates the surface in [Hardy's detuning formulation](https://github.com/eliottcassidy2000/math/blob/d50fa758652105cff323351a8ef7513071535f3c/research/hardy-erdos-omission-rational-aspect-resonance-density.md).

Proof. The first limiting width-two band is the polytope W={0<=t,x,y<=1; x>=t,y>=t,x+y>=1}. The second is its full reflection and has the same measure. The phase surface is qy-px-dt=0 mod 1 with normalized Haar measure. Equivalently parametrize it by independent uniform t,z, with x={qz}, y={pz+dt/q}. The Fourier representation of the band's measure uses the integrals over W of exp(2*pi*i*n*(qy-px-dt)), with n in Z. This representation can be justified by smoothing the periodic delta in its one transverse coordinate; the polytope boundary has zero surface measure, and the integrals below give an absolutely summable series. The zero mode is volume 1/4.

Write the vertices in (t,x,y) order:
A=(0,0,1), B=(0,1,0), C=(0,1,1), D=(1,1,1), E=(1/2,1/2,1/2). Split at the plane through A,B,D into ABCD and ABDE, with determinant volumes 1 and 1/2. The respective vertex heights of the linear functional are q, -p, q-p, h=q-p-d, h/2.

For a tetrahedron of determinant magnitude V, with distinct vertex heights h_j, its exponential integral at frequency z is

    V z^(-3) sum_j exp(z h_j)/product_{k!=j}(h_j-h_k).

For instance the formula follows by integrating over nonnegative barycentric variables with fixed sum; the Laplace transform in that sum is product_j (s-z h_j)^(-1), whose partial fractions invert to the displayed expression at total sum one. Coincident heights are evaluated by continuity. At z=2*pi*i*n all exponents at the vertices are real signs (heights are integers or half-integers), so with distinct heights the expression is purely imaginary. Positive and negative modes cancel. A double height H in a tetrahedron contributes to the real part exactly V exp(zH)/(z^2 (H-U)(H-V')), where U,V' are the other two heights: this is the derivative of the numerator in the confluent formula, while the other terms remain imaginary. In this classification there are never triple heights within one tetrahedron; each repeated height H is an integer. The total correction to the spread-three frequency from that tetrahedron is therefore V/[6(H-U)(H-V')], using sum_{n>=1} 1/n^2=pi^2/6 and multiplying the first-band measure by -2.

The only repeated heights in ABCD are C=D at d=0, A=D at d=-p, B=D at d=q. In ABDE they are A=D or B=D in those same cases, A=E at d=-(p+q), B=E at d=p+q, and D=E at d=q-p. Substitution gives the table, including the additive case p=q=1,d=0 where repetitions lie in different tetrahedra. This concerns only the stipulated host, not either unrestricted Erdős problem.
