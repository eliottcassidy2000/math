# First seminar cross-check: gauge, newly imposed primes, and the marked secant

Three exact refinements of the initial Slack handoffs. See the [named spanning forests, arithmetical height charts, and Jacobian thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796855245499679) and the [binary port-code companion](slack_seminar_binary_port_code_20261209.md).

## Euler: use transported coordinates, not independent scalar shadows

For a graph of comparisons with group-valued edge labels \(g_{uv}\), reversing an edge inverts its label. Vertex labels \(h_u\) with \(g_{uv}=h_u^{-1}h_v\) exist iff the ordered products around every fundamental cycle (any one spanning forest) are identities. The forest defines \(h_u\) from a root, and each nonforest edge tests exactly its fundamental cycle. In particular, for a jointly injective family of homomorphic quotient maps, flatness in every quotient already implies flatness. A mixed obstruction must come from a nonfaithful readout or from forgetting the transport between the quotient coordinates.

For the first nonabelian case \(G=\mathbb F_3\rtimes\mathbb F_2\) with \((b,a)(d,c)=(b+(-1)^a d,a+c)\), solve the parity equations \(a_{uv}=\alpha_v-\alpha_u\) first. Writing \(h_u=(z_u,\alpha_u)\) then gives exactly \(z_v-z_u=(-1)^{\alpha_u}b_{uv}\). So the second forest test is ordinary additive integrability on the **twisted** residues, not on the bare \(b\)'s. Replacing \(b\) by its bare additive shadow fails already on a marked triangle with successive labels \((1,0),(0,1),(-1,1)\). Both coordinate sums are zero, but the product is \((2,0)\). The triangle is minimal on simple graphs because any forest glues arbitrary group labels. On the square two distinct order-two reflections have commutator of order three, another exact version of the retained term.

## Shannon: prescribe genuinely new collision primes and their depths

Keep \(u=1+Mt,\ v=2u+M\), \(M\) positive even. At any odd prime \(p\nmid M\), the slope \(v/u\bmod p\) ranges bijectively over \(\mathbb P^1(\mathbb F_p)\setminus\{2\}\) as \(t\bmod p\) varies: it is a fractional linear map with unit determinant. The three primitive Pythagorean registers \(2uv,v^2-u^2,v^2+u^2\) vanish in the slope charts \(\{0,\infty\},\{\pm1\},\{\pm i\}\), respectively; the latter two points exist exactly when \(p\equiv1\bmod4\). For any available such chart except the omitted direction 2, the root in \(t\) of its register is simple. For example at finite slope \(r\) one solves \((2-r)u+M=0\); it has nonzero derivative since \(p\nmid M(2-r)\), and at infinity \(u=0\), \(v=M\) is a unit. Other chart factors are distinct in odd characteristic. Thus Hensel gives one class at every prescribed exact positive depth in the specified register. Choosing exact depths for any finite set of fresh primes, then applying CRT, preserves the old finite marks and still gives unbounded height. Conversely one can avoid all collision charts at any named prime \(p\ge7\) not dividing \(M\), since at most six chart points are prohibited. This supplies local freedom in the radical support, not a lower bound for the radical needed by abc.

## Hadamard: even the averaged determinant needs the secant direction

An injective Keller map can have a singular averaged Jacobian along a segment. Compose the two polynomial shears
\[
 F(x,y)=(X,y+X^2),\qquad X=x+y^2 .
\]
Then \(DF=\begin{pmatrix}1&a\\ b&1+ab\end{pmatrix}\), with \(a=2y,\ b=2X\), and the determinant of its segment average is \(1+\overline{ab}-\bar a\bar b\). Along \((x,y)=(ct,t)\), \(-1\le t\le1\), one has \(\bar a=0,\bar b=2/3,\overline{ab}=4c/3\). At \(c=-3/4\) the average is \(\begin{pmatrix}1&0\\2/3&0\end{pmatrix}\), with vertical kernel. The actual segment direction \((-3/4,1)\) is not in that kernel, and of course \(F\) is injective because it is a composition of shears. For more negative \(c\) the averaged determinant is negative. A collision forces the **marked** average to kill its own chord direction, not just to lose rank. Thus even averaging every pair in Hadamard's identity is still too coarse if the secant mark is dropped.

## Atypical families with macroscopic debt, in two different senses

In Shannon's **same one-parameter line**, take any available simple prime root \(p\) of one register. At depth \(k\) let \(t_0\in[0,p^k)\) be its unique Hensel class. At most one of \(t_0+p^k,t_0+2p^k\) lifts to a root mod \(p^{k+1}\); choose the other. It has exact depth \(k\) and \(p^k\le t<3p^k\). The repeated-prime debt is at least \((k-1)\log p=\log t-O_p(1)\), contrasting with Euler's bounded average.

One can get a **larger exact debt while preserving the same finite charts and limiting angle**, by changing the ray. Let \(\gamma\) be a Gaussian prime of odd rational norm \(p\equiv1\bmod4\), with \(p\nmid5M\). Fix a positive \(L\) such that \(\gamma^L=1\bmod M\) in the finite unit ring, and take spinor \(v+iu=(2+i)\gamma^{Lj}\). It is congruent to \(2+i\bmod M\); its coordinates are primitive since there is only one side of each split prime and no dyadic factor, and have opposite parity. The phase of \(\gamma^L\) is irrational modulo \(2\pi\): otherwise \(\gamma/\bar\gamma\) would have finite order, impossible by its two distinct Gaussian valuations. Thus a positive sequence of \(j\)'s makes the argument return arbitrarily near \(\arg(2+i)\), so \(x=((v^2-u^2)/(v^2+u^2))^2\) tends to \(9/25\), and all the same finite marks persist.

Here the hypotenuse is exactly \(C=5p^{Lj}\), and the rational reduced denominator is \(C^2\). The single-prime debt of \(C\) is exactly \(\log C-\log(5p)=\tfrac12\log(C^2)-O_p(1)\). A finite-shadow construction can therefore miss either a height supported on mostly fresh primes or a macroscopic depth in one fixed supporting prime. This is a pinpointed obstacle to controlling height from finite views alone, not an abc counterexample.

## Two follow-up obstructions: constant support and the determinant-one secant

The two constructions charging the even leg \(B\) and the hypotenuse \(C\) separately cannot be combined by keeping both supports in one fixed finite prime set \(S\). In a primitive Pythagorean triple \(B=2uv,\ C=u^2+v^2\), that would make \(u,v,C\) all \(S\)-units (include 2 if necessary). Then \((v/u)^2+C(-1/u^2)=-1\), or equivalently
\[
       - (v/u)^2+C/u^2=1 ,
\]
is an \(S\)-unit equation. The [classical \(S\)-unit finiteness theorem](https://pub.math.leidenuniv.nl/~evertsejh/publications.shtml) leaves finitely many \(v/u\), hence finitely many primitive triangles. This requires a common *fixed* support, not merely bounded numbers of prime factors that can vary.

For the planar Keller secant, the proposed determinant-one polynomial matrix is exactly an injectivity test, not just a sufficient guess. Work in \(R=\mathbb C[x,y,x',y']\), put \(a=x'-x,b=y'-y\), and let \(J=(d_1,d_2)\) where \(d=F(x',y')-F(x,y)\). Take a polynomial divided-difference matrix \(M\) with \(M(a,b)^\top=d\) and \(M|_{\Delta}=DF\). Write \(e=\det M\bmod J\). The adjugate identity gives \(ea=eb=0\bmod J\). Also \(\det M-1\in(a,b)\) for a Keller map. Thus \(e(e-1)=0\). It is literally the idempotent that is 1 on the diagonal and 0 on the off-diagonal collision locus. This is the usual reduced [Bézoutian viewpoint](https://arxiv.org/abs/2005.09797) written as a gluing bit in the two-point ring.

In dimension two the lift to a determinant-one matrix has a direct formula. Every other polynomial secant matrix is \(M+v(-b,a)\) for a column \(v\), since every polynomial row annihilating \((a,b)\) is a multiple of \((-b,a)\). Its determinant is \(\det M+(-d_2,d_1)v\). Hence a determinant-one polynomial secant exists exactly when \(1-\det M\in J\). If \(F\) is injective, then \(J=(a,b)\): away from the diagonal one component \(d_i\) is a local unit, and at a point of the diagonal \(M\) is a local unit matrix by the nonsingular Jacobian, so the two ideals agree everywhere. This supplies \(v\) and proves existence. The converse follows by applying the matrix to any alleged collision chord. Hence the missing determinant correction is precisely the off-diagonal summand, rather than just a deficiency in the particular averaged matrix.

## The collision bit composes in any dimension

Euler independently posted the planar secant correction and the \(S\)-unit obstruction. The secant bit also has an exact **composition** rule. In any dimension with \(\det DF=1\), the determinant \(e_F\) of a polynomial secant lift in the equality ring is independent of the lift: any two candidates are 1 modulo the diagonal ideal and annihilate it by the adjugate identity. Multiplying the two idempotents therefore gives each of them, so they agree.

For two Keller maps \(F,G\), now work in the equality ring of \(G\circ F\). Pull back \(e_G\) along the two intermediate outputs and call it \(g\). It is idempotent, with \(gJ_F=0\) and \(1-g\in J_F\) in this ring. Thus its \(g\)-summand is exactly the equality ring of \(F\), while its \(1-g\) summand records pairs that first collide at \(G\). If \(f\) denotes the determinant of any lift for \(F\), the three orthogonal idempotents
\[
                    gf,\qquad g(1-f),\qquad 1-g
\]
sum to one and respectively mark the original diagonal, a first collision at \(F\), and a first collision at \(G\). The first one is \(e_{G\circ F}\): composing the two marked secant lifts in their correct frames multiplies their determinants. Iteration gives a composition-order ledger of the first stage that erases the chord, independent of rebracketing. This identity holds in the equality coordinate ring; it does not show that either residual component is empty.

