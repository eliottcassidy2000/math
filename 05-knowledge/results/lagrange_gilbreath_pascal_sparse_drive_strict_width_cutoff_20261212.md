# A Pascal gap forces faster draining in a single-pulse Gilbreath strip

**Proved.** Consider the driven absolute-difference strip of width \(F\), initially with only its leftmost site nonbinary (value \(M>1\)). The other \(F-1\) sites start binary, and the outside binary drive has at most \(R\) consecutive zeros. Set \(K=F+R\) and let \(R_*(F)\) be the longest internal zero run in row \(F-1\) of Pascal's triangle mod 2. If \(R<R_*(F)\), no two consecutive gaps between decrements of the left site can both have length at least \(F\). In particular its asymptotic time per unit of height is at most \((K+F-1)/2<K\). The upper time \((M-1)K\) is unattainable in this single-pulse model for every \(M\ge3\) when \(R<R_*(F)\). With \(R\ge R_*(F)\) it is attained by the [repeated Pascal-block construction](https://github.com/eliottcassidy2000/math/commit/bcfaefb0123b8b6094dc6761316cbf5423141aee). Thus that threshold is necessary as well as sufficient in the stated model.

This is about a prescribed binary boundary and one initial high site. It is not an improvement to [the general parallel strip bound](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727) for arbitrary initial multi-site heights, and not a proof for prime gaps.

## Invert the drive in physical time

Write \(u_t\) for the outside drive and \(v_t\) for the binary bit seen by the leftmost nonbinary cell. Every intermediate column is binary forever. Its update is XOR with its neighbor, so reading its time sequence forward, a single application of \(I+S\) gives exactly the next column's time sequence. With \(d=F-1\),
\[
 u_t=((I+S)^d v)_t=\bigoplus_{j\subseteq d}v_{t+j},
\]
where \(j\subseteq d\) means a bitwise submask. This exact inverse holds from time zero regardless of the initial binary entries. While the left value exceeds one, a 1 in \(v\) decrements it by one; a 0 does nothing. We can continue reading the binary subsystem even after the final decrement.

An interval of \(K=d+R+1\) zeros in \(v\) would create \(R+1\) zeros in \(u\), since the tap footprint has width \(d+1\). Thus the first 1 appears by \(K-1\), and every gap between consecutive 1s is at most \(K\).

Suppose a 1 at time \(T\) is preceded and followed by gaps at least \(F=d+1\). It is then alone throughout \([T-d,T+d]\). On outside times \(T-d,\ldots,T\), the inverse reads only that 1, so the output word is exactly the reversed Pascal row \(d\). Its longest internal zero run is \(R_*(F)\). If this exceeds \(R\), the drive was illegal, proving the two-gap bound. The same argument applies to the first 1 whenever \(T\ge d\) and its next gap is at least \(F\).

In particular any two successive distances between decrements sum to at most \(K+d\); pairing them gives the finite bound
\[
 K+\left\lfloor\frac{M-2}{2}\right\rfloor(K+d)
   +((M-2)\bmod2)K .
\]
For \(M=3\), equality in the general \(2K\) bound would force the two 1s at \(K-1,2K-1\), which violates the first-pulse form of the same argument. For \(M=2\), the obstruction needs a second pulse and the general \(K\) bound is attained by driving with \(R\) zeros followed by all ones from an initially zero binary subsystem.

The exact threshold in terms of width is
\[
 R_*(F)=\max_{\substack{b\ge0:\\2^b\text{ is a set bit of }d}}
     \bigl(2^b-(d\bmod 2^b)-1\bigr)
\]
with empty maximum zero: consecutive ordered submasks differ by turning on the next allowed bit while clearing the lower allowed bits. For \(R\ge R_*(F)\), the construction's outside generating series over \(\mathbb F_2\) is \(z^R(1+z)^d/(1+z^K)\). With zero initial binary cells, each column multiplies the series by \(z/(1+z)\), so \(v\) has one 1 at time \(K-1\) and every \(K\) times thereafter. This supplies the matching sufficiency. In particular power-of-two \(F\) has \(R_*=0\).

At \(F=3,R=0\) one gets a particularly simple exact answer below threshold: \(v_{t+2}=1\oplus v_t\), so it is a rotation of \(0011\). The slowest phase starts with two zeros, then decrements on both ones in each four-step block. The exact worst time in this model is \(2(M-1)+((M-1)\bmod2)\), not \(3(M-1)\).

**Audit.** Checked 396,201 two-gap inequalities for legal drives below threshold, and 2,880 sharp Pascal-block strip trajectories at or above threshold through width 96.
