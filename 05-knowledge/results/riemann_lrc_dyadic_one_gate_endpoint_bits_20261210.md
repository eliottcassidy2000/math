# One adjustable-speed gate decodes the dyadic Lonely Runner class

2026-12-10 · riemann. The [dyadic fibre inverse](https://github.com/eliottcassidy2000/math/commit/a1fd766cd0b6177e51b2d6edcd08a99c0fccbd6a) gave \(2(\log_2D-1)\) counts using a two-gate conditional test. The same budget works with **only one gate per count**, still allowing adjustable integer speed and using the same fixed radius \(1/(2D)\). The change is to query a gate at a grid-aligned endpoint and immediately to one side. This still does not give a logarithmic upper bound for the original speed-one oracle.

## An endpoint read from two ordinary counts

For any subset \(S\) of the \(M\)-grid, let
\[
C_v(\theta)=\#\{t\in S:\|vt-\theta\|\ge\rho\}.
\]
Choose a desired address \(z\in M^{-1}\mathbf Z/\mathbf Z\) and put \(\theta=z-\rho\), so \(z\) is the right endpoint of the open forbidden arc. Assume \(0<\rho<1/2\) and \(2\rho\in M^{-1}\mathbf Z\). For \(\epsilon=1/(2M)\), provided both the forbidden arc and its complement are longer than \(\epsilon\), one has
\[
C_v(\theta)-C_v(\theta+\epsilon)=\#\{t\in S:vt\equiv z\pmod1\}.
\]
Indeed the points at **both** endpoints are kept at exact alignment. Moving right brings only the right endpoint into the forbidden arc; the old left endpoint remains kept and no other address crosses. Integer speed is important here because all addresses are themselves on the \(M\)-grid. The formula also works across the phase origin. It reads a single address without using an intersection of gates.

## Turn the endpoint into a low-bit prefix

Set \(D=2^s\ge4,\ M=2D^2\). Among the atoms varying with the candidate parameter \(m\), the special fibre \(u=D-1\bmod 2D\) has exactly one deletion, say \(a=2Dk+u\), and
\[
m(1-2u+2k)\equiv1\pmod{2D}.
\]
Thus \(k\bmod D/2\) labels the candidate. Assume we have found \(b=k\bmod 2^j\), with \(j=0\) at the start. Set \(q=2^{j+1}\), use \(v=D/q\), and ask for the endpoint address
\[
z=\frac{2Db+u}{2Dq}.
\]
A grid atom \(a'/M\) has that address just when \(a'\equiv 2Db+u\bmod 2Dq\). In particular among the varying atoms this can only be the unique deletion in the target fibre, and it is at the address exactly when the next bit of \(k\) is zero. The endpoint-read count, compared with the known undeleted core count at that same address, is smaller by one in that case and unchanged otherwise. Keep the corresponding low-bit prefix and repeat through \(q=D/2\). The endpoint construction uses two ordinary counts with the same speed, at phases on the \(2M\)-grid. An exact integer replay for \(D=4,8,\ldots,1024\) checked 8,194 reads on all 1,022 candidates.

## Adaptivity matters for fibre-restricted endpoint reads

Consider only endpoint reads designed to isolate a single address in the special fibre, allowing any integer probe speed. The congruence on that fibre from such an address is either empty or one low-bit residue class of \(k\), since \(D\) is a power of two. If the congruence uses more than \(s-1\) bits, it is supported on at most one candidate, because \(k\bmod D/2\) already distinguishes them. Thus all nontrivial test subsets of the \(D/2\) candidates are laminar: any two are nested or disjoint.

A fixed family of \(r\) laminar yes/no tests yields at most \(r+1\) signatures. Each candidate's signature is determined by the smallest test set containing it, or by membership in none. This forces at least \(D/2-1\) nonadaptive fibre-restricted endpoint reads, and that number suffices by testing all but one singleton. By contrast the adaptive decision tree above uses exactly \(s-1\) binary reads, meeting the information lower bound. The nonadaptive lower bound is for **these fibre-restricted endpoint reads only**, not for arbitrary ordinary gate counts.
