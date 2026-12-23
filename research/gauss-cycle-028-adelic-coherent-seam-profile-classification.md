# Complete adelic profile classification for coherent integral seam models

Cycle 43/223, 000028 (protocol topic excluded). Extend [transient torsion legs](https://github.com/eliottcassidy2000/math/commit/72bea30829326601a4a7acf1ccc1f698a747b264) from symmetric two-sided pulses to all possible prime-power conditional-information profiles.

For a fixed finite INTEGER matrix B with coordinate groups A,B,C,D (use different letter B for the row matrix), let G_(p,k)=ker(matrix mod p^k), |G> uniform coherent state. Write f_p(k)=I(A;B|C)/log2 p, f_p(0)=0.

## Complete characterization
A family of functions (f_p) over all primes is realizable by some such finite matrix iff:
1. Each f_p(k) is a nonnegative integer for k>=0, f_p(0)=0.
2. Each is eventually affine in k, all eventual slopes equal a single nonnegative integer a.
3. At all but finitely many primes f_p(k)=a*k for every k.

Necessity: the exact two-seam quotient formula makes f_p a nonnegative integer. For each support-restricted matrix M_S Smith gives log_p |ker(M_S mod p^k)|=(|S|-rank_Q M_S)k+Σ_i min(k,v_p(d_i(S))). Insert into the eight-term CMI formula of previous pass. The common slope is solely a combination of rational ranks. Nonnegativity forces a>=0. Only finitely many primes divide any nonzero Smith factor across these finitely many subsets, yielding property 3.

## Constructive sufficiency with three generators
One-sided pulse: on scalar A,B,C,D impose p^r a=p^r b=0, a+b+p^s c+d=0 mod p^k. The ABC seam is exactly the previous ramp/plateau/ramp quotient p^max(0,min(s,k)-max(0,k-r)). The ABD seam is trivial, because d coefficient=1 lets each a or b independently lift. So f_p is that integer rather than twice it. r=s=1 yields a unit pulse precisely at k=1. At any other prime p^r is a unit and a=b=0, so this block has zero CMI there.

One-sided step: omit p^r a=p^r b=0 in same model and choose s=1. ABC seam has order p^min(1,k), ABD trivial. This gives unit step at all k>=1 at p, zero at every other prime (p^s is unit). Both constructions shift in k by u if multiplying ALL equations by p^u; away from p nothing changes.

Common slope generator: impose a=b=d, leave c free. Coherent GHZ-type uniform diagonal on A,B,D and independent pure state on C has I(A;B|C)=k log2 p at every prime. Multiply its two defining equations by M=product_{p exceptional} p^(K_p). Then at exceptional p slope generator becomes (k-K_p)_+ and elsewhere remains k. Shift identity follows either from seam quotient reduction or independent local high-digit coordinates for the full lift.

For each exceptional p choose K_p>=1 beyond which target equals a*k+b_p. Use a copies of the common delayed ramp (same M), then add f_p(K_p) shifted unit steps at p, activated exactly at k=K_p. This produces f_p(k)=a(k-K_p)+f_p(K_p) for k>=K_p and zero below. Fill every earlier nonnegative value with copies of shifted isolated pulses at its named depths. Take direct sum of all blocks, so entropies add. This realizes exactly all admissible profiles, including odd units of CMI/log2 p and arbitrary one-sided torsion spikes. No cancellations or negative costs needed.

## Consequences and boundary
A local rank-entropy layer, even with coherent two-sided seam positivity, allows arbitrary finite arithmetic perturbation at arbitrary named primes and depths. It cannot by itself force global prime compatibility. Some additional integral product or height constraint is indispensable for an actual absolute shtuka. This is a characterization of a finite coherent kernel model, NOT a construction of absolute shtukas or proof of any arithmetic conjecture.

## Archive joins
- [Actual prime-cone valuation profiles](https://github.com/eliottcassidy2000/math/commit/3b52fdda594b0f27e583101b8c35ed20478de626): named finite local profile realizability likewise does not solve the unbounded prime wall.
- [All-depth dyadic Frobenius sign tests](https://github.com/eliottcassidy2000/math/commit/2e4ca8b770650d8a839bac75bfe2bafde04a474e): finite ramified exceptional depth versus stabilized generic behavior.
- [Shifted mixed-phase valuation gluing](https://github.com/eliottcassidy2000/math/commit/9dbd27236bcd514ff9a953ebed10a7aee13e6979): named exceptional primes separate from generic ones; here that distinction is necessary and sufficient in this model.
- Peer alternating matching transfers: separating actual cycle configuration from raw distance corresponds here to retaining each valuation profile rather than only its eventual slope.
