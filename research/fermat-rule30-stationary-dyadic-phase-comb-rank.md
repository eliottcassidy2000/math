# Stationary Rule 30: inherited dyadic phases are a nested cyclic quotient

The [all-rule atlas](fermat-wolfram-256-rule30-gilbreath-edge-atlas.md) writes Rule 30 from the single public impulse as a Rule 150 part L=1+X+X^(−1) and additive nonlinear source at each tick. The [early-offset ledger](rule30-all-dyadic-offset-early-ledger-rim-inversion.md) concerns paired individual center reads. The result here concerns parities in named time-residue classes of an entire block. It determines the inherited part, not the late nonlinear contribution.

Let N be a power of two and Y=u_N, supported on [−N,N]. For time N+t, the portion inherited from Y is L^t Y (meaning the unique Duhamel term before any source from step N onward). Fix a power of two M<N. For each a=0,...,M−1 take the XOR of inherited center reads at t=a mod M, 0≤t<N. Call this B_M(a). Let U_M(j) be the sum of Y coordinates with j mod 2M. Then exactly
     
    B_M(a) = (L^a U_M)(M) on the cycle Z/(2M).

In fact the time kernel is L^a times sum_(q=0)^(N/M−1) (L^M)^q. In F2 the sum equals (1+L^M)^(N/M−1). Frobenius gives 1+L^M=X^M+X^(−M), so the kernel after L^a is a unit-coefficient comb of displacements from −N+M to N−M spaced 2M apart. The next comb sites would be ±(N+M); they are outside the support of L^aY since a<M. Every site of the congruence class that can contribute is therefore in the finite comb, not a wraparound error.

## The exact rank and the lost coordinate

Define V_M(0)=U_M(M) and V_M(d)=U_M(M−d)+U_M(M+d) for 1≤d<M. The B_M(a) are invertibly triangular in V_M(d): the radius-a Rule 150 kernel is reflection invariant, has outer coefficients one, and cannot touch d=M. This gives rank exactly M for arbitrary inherited rows in the radius-N box. The class U_M(0) is not read. Nor are the two reflection partners distinguishable individually. The rank is a linear statement on the ambient rows, not a claim that the fixed Rule 30 seed writes independent choices.

For 2M<N the next quotient has exactly M new independent bits. Indeed folding from period 4M to 2M gives V_M(0)=V_(2M)(M) and V_M(d)=V_(2M)(M−d)+V_(2M)(M+d) for 0<d<M. On the time side this is B_M(a)=B_(2M)(a)+B_(2M)(a+M). Thus spatial reflection about the opposite residue is the exact dual of merging time phases.

For M=1 this says the inherited contribution over the whole block is the parity of all odd sites at time N. For M=2 the phases read U_2(2) and U_2(2)+U_2(1)+U_2(3). All 120 phase entries at cuts N=2,4,8,16,32,64 agree with direct single-seed evolution up to the cut and affine continuation thereafter, also checking the displayed nesting.

Relation to the [ordered right-rim jump-two test](https://github.com/eliottcassidy2000/math/commit/db559d6ace2c65c1b337cb5a3e44c26c149f10ae): that test needs an ordered nonlinear read to distinguish equal occupations. Here one can specify exactly which linear combinations survive at the stationary center before the late sources enter. Their unknown contribution is a vector in the same phase register, not just one scalar parity. This does not prove center nonperiodicity, nonzero bias, or integer Gilbreath cooling.
