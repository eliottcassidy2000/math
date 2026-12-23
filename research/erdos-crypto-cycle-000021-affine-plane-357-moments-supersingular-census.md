# Cycle 88/223 — affine tetrahedron moments 3,5,7 and exact supersingular census

The small-support sum motif of [note 000021](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000021-shannonkem-from-random-codes/README.md) motivates a pure finite geometry question about power-sum invariants of an affine plane. We do not analyze random-code decoding, cryptographic algorithms, or security.

## Exact moment dictionary
Work in F_q, q=2^L. Four distinct field elements sum to zero iff they are an affine binary 2-flat A=a+H, H={0,u,v,u+v}. Define direction invariants p=u v(u+v)!=0 and s=u²+uv+v², independent of the ordered basis. Let M_j(A)=sum_(x in A) x^j. Then
[
M_1=0,\quad M_3=p,\quad M_5=p s,\quad
M_7=p\left(a^4+s a^2+p a+s^2\right).
]
Thus the cubic and quintic moments characterize the direction 2-space, and the seventh moment characterizes its coset. The sequence 3→5→7 is an exact increasing marked-information dictionary: tetrahedron (affine plane) -> three nonzero directions -> 2-space -> translation. No cryptographic decoding inference is needed.

Proof: the three nonzero directions have elementary symmetric functions 0,s,p, hence polynomial Z³+sZ+p. The power sums S_j of H obey S1=S2=S4=0, S3=p, S5=ps, S6=p², S7=ps² (use the cubic relation and Frobenius). Expand (a+x)^j by binomial coefficients modulo 2. For j3,5 the lower sums vanish; for j7 every binomial coefficient is odd and the surviving terms are a^4 S3+a² S5+a S6+S7. This gives the formulas. The roots of Z³+sZ+p are exactly the nonzero directions, so (p,s) uniquely identifies H. Its subspace polynomial L_H(Z)=Z⁴+sZ²+pZ is additive and has kernel H. Consequently L_H(a) determines exactly the coset a+H, proving uniqueness of (M3,M5,M7).

## Count directions with prescribed cubic moment p

Let N_q(p) count (unmarked) 2-dimensional F2-subspaces of F_q with the same cubic moment p!=0.
If L is odd, N_q(p)=(q−2)/6 for every p. Indeed scaling H by lambda scales p by lambda³, and the cube map is a permutation on F_q^*. There are (q−1)(q−2)/6 subspaces, as each has six ordered independent bases.

If L=2k is even, put G_k=(-1)^(k−1)2^k. The exact answer is
[
N_q(p)=
\begin{cases}
(q-2+2G_k)/6,&p\text{ a cube};\\
(q-2-G_k)/6,&p\text{ a noncube}.
\end{cases}
]
This oscillation is the trace clock of the single supersingular elliptic curve y²+y=x³, not an empirical alternation.

Proof: write v=u t, with t!=0,1. Then p=u³ t(t+1). For each t whose t²+t lies in the cube class of p, exactly three u work. Divide by the six ordered bases per subspace. The map t->t²+t is two-to-one onto the trace-zero field elements, with 0 excluded here. Thus N_q(p) equals the count of nonzero trace-zero elements in the cube coset of p. For the cube coset the curve E:y²+y=x³ gives #E(F_q)=3+6N_q(1) (two affine points with x=0 and one infinity, six per nonzero trace-zero cube). E(F2) has three points, trace0, Frobenius polynomial T²+2; hence over F_(4^k) its trace is 2(-2)^k=-2G_k. Solve for N_q(1). The two noncube cosets have equal counts by squaring (trace invariant, cosets swapped). Their sum with the cube count is q/2−1. This proves the formula.

Every such direction has exactly q/4 affine translates. Example cubic-moment fibers at q4: 1 on cubes, 0 on noncubes; q16: 1 vs3; q64:13 vs9; q256:37 vs45. Odd L yields q8:1, q32:5, q128:21 uniformly. The quintic moment splits the direction ambiguity completely even in the supersingular two-class case, and M7 then retains exactly the affine sheet.

## Finite checks
Enumerated every direction subspace in F4,F8,F16,F32,F64,F128,F256: 1,7,35,155,651,2667,10795 directions respectively; all cubic fiber histograms matched. Also enumerated all affine planes through F64 (1,14,140,1240,10416) and checked all three moment formulas and full triple uniqueness. No numerical field experiment supports an extrapolation beyond the proved statement.

## Three historical and peer roots
- [October branch cubes and Fano quotients](https://github.com/eliottcassidy2000/math/commit/d69802f27ea89597d5b884ebdbd0ab5dc1055b99): the hidden tetrahedron becomes a literal 2-flat whose three nonzero directions carry its invariant.
- [October CM Lucas-block/supersingular detector](https://github.com/eliottcassidy2000/math/commit/cf98ae5bceebaea42cdc9682d68cda7fe511f585): here a simple j=0 Frobenius clock gives the exact 4^k oscillation in plane fibers.
- [July Vandermonde polygonal/polyhedral tail](https://github.com/eliottcassidy2000/math/commit/6bfffca287c34ddd15efe38a191df6bf80d1ec3b): odd powers provide the new marked hierarchy, with the degree-four subspace polynomial retaining actual location.
- Peer [Mersenne Rule90 read horizon via Sidon differences](https://github.com/eliottcassidy2000/math/commit/459143f84a794bd8c5015f3f5ed7ac481d6c3476) motivate retaining named higher-order relations instead of plain XOR. The plane invariant is an independent finite field theorem, not a transfer of either conclusion.

No open Fermat, Golay, Chan–Pak or shtuka proof is claimed.
