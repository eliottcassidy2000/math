# Exactly when one edit at each boundary hides one suffix flip

In a dyadic packet of duration T=2^k, T≥2, let a=(-j-1) mod T be the complemented address of a suffix flip and z=(-L-1) mod T the width parameter. The [width-twisted parity law](https://github.com/eliottcassidy2000/math/blob/dab05822958aebc727c449dd419b4f09aa25905e/research/gilbreath-pascal-quarter-width-raw-mask_20261215.md) says that the target is (1+v)^a in F2[v]/v^T, and a terminal edit at time r contributes v^r(1+v)^(z-r). An incoming edit at time i contributes v^i.

**Classification.** There exists a mask using *exactly one* incoming bit and *exactly one* terminal bit iff either:
* z=0 and a=b or T-b for some power of two b<T;
* z=b is a power of two less than T and a is either 0 or b.

This concerns using one at each; it does not claim the resulting mask is nondominated by a pure mask. In particular in the z=b cases one of the boundaries already has a pure one-bit explanation. In the z=0 cases with a=T-b and T/b≥4, both pure costs exceed one: indeed in the incoming dictionary the weight is 2^popcount(a), and in the terminal dictionary the transformed target is (1+v)^(-a)=(1+v)^b, of weight two. For a genuinely strict improvement over both pure costs at budget (1,1), each would have to exceed two; this classification rules that out.

**Proof.** If r=0, the target difference of two Pascal columns must have weight one. Its two supports have sizes powers of two and share the constant bit. To differ by one point, one is the singleton and the other a two-element submask set. Hence {a,z}={0,b}. Conversely this gives the required singleton difference at incoming time b.

If r>0, comparison of constant terms forces i=0 and a>0. The first nonzero power of (1+v)^a+1 is b, the least set bit of a, so r=b. Put q=z-b mod T, and w=v^b. The left side after dividing by v^b has powers only in multiples of b, modulo v^(T-b). Thus q has no lower bits: otherwise its least lower bit gives a forbidden nonzero term below b in (1+v)^q. Write M=T/b, A=a/b, Q=q/b. The equality reduces to (1+w)^A+1=w(1+w)^Q modulo w^M. Set x=1+w; the quotient is F2[x]/(x^M-1). The equality of Laurent monomials is x^A+1=x^(Q+1)+x^Q. Both are two distinct monomials in the standard cyclic basis, so either A=1,Q=0 or A=M-1,Q=M-1. In original variables, these are (a,z)=(b,b),(T-b,0). All implications reverse. The budget and proof concern parity masking only, not actual prime carry realization.

Direct enumeration checked all 5,460 width/address cases for T=2,4,8,16,32,64. At each (L,a), try all r and test whether the target XOR the terminal column has Hamming weight one.
