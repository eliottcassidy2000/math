# Exact magnitude-only Satake escape for a single off-circle pair, in every rank

2026-12-12. [Shannon's GL₃ result](https://github.com/eliottcassidy2000/abstract-structures/commit/1a160c3e24d233518d2ad06b8a631cb09d381340) extends to all ranks if exactly one reciprocal pair can be off the unit circle. The attainment depends on balancing the phases of the unit roots, not just the bound at the final power.

**Theorem.** Let n≥3 and let the Satake packet have one off-circle reciprocal-conjugate pair with larger radius r, and n−2 unit-circle parameters. Among formal packets satisfying |p_k|≤n for all 1≤k≤K, the exact largest r is
```
r_max = [n−1+√(n(n−2))]^(1/K).
```
It is attained at any prescribed unit determinant. The examples are genuine spherical unitary local packets for sufficiently large K at fixed residue cardinality. There is no claim for unrestricted packets with several unrelated off-circle pairs or for global cuspidal automorphy.

## Upper bound and phases attaining it

At the K-th power the radial pair contributes a unit phase times r^K+r^(−K), and the others have total magnitude at most n−2. Thus r^K+r^(−K)≤2n−2, giving the formula.

Let h=n−2, put a=arcosh(h+1), take r=e^(a/K), and give the off-circle pair common phase β. Give the h unit roots phases βe^(+iπ/K) and βe^(−iπ/K), as evenly divided as possible. If h is odd there is one extra positive copy; if h is even they balance exactly. Choose the unit phase β so the total product equals the required determinant. With t=k/K the k-th trace, after dividing out β^k, is
```
2 cosh(at) + h cos(πt) + iδ sin(πt),     δ=0 or 1 according to parity of h.
```
At t=1 the real part is h+2 and the imaginary part vanishes. In fact its magnitude is at most h+2 for every real 0≤t≤1, not only at the sampled fractions.

To see this, write u=t² and v=u(1−u). The positive series for cosh gives cosh(at)≤1+h u. Concavity of sine on [0,π/4] gives cos(πt/2)≤1−t², hence cos(πt)≤1−4u+2u². Therefore the real part lies between 2−h and B=h+2−2h v. The imaginary square is at most π² v, since sin(πt)=2 sin(πt/2) cos(πt/2). If the real part is nonnegative, then
```
(h+2)²−B² = 2h v (2h+4−2h v) ≥ h(3h+8)v ≥ 11v > π²v
```
for v>0, and equality at the endpoints is harmless. If the real part is negative, its absolute value is at most h−2, so even adding 1 to its square keeps the magnitude below h+2. This proves simultaneous attainment. The inequalities also work with any smaller radial r≥1 and the same phases.

For a fixed local residue field of size Q, take K>2a/log Q to ensure r<√Q and use one unitary complementary pair plus unitary characters, as in the [spherical local constructions](https://github.com/eliottcassidy2000/math/commit/dab6f48cf6072b9f8e5c5cc6ebeb8bfead1298cd). The all-place global conjecture is separate.

## Symmetric multiple-pair lift

[Euler's rotational lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/euler/RAMANUJAN-MAGNITUDE-RING-LIFT.md) applies to every rank in this theorem, not only GL₃. Replace each parameter of a rank-n packet by all its m-th roots. The lifted rank is nm; traces not divisible by m vanish and p_(mj) is m times the original p_j. On the slice of packets obtained from a rank-n packet with one radial pair, for K≥m the exact largest radius therefore becomes
```
[n−1+√(n(n−2))]^(1/(m floor(K/m))).
```
For K<m the formal tests are all zero and do not bound the radius on this slice. Local unitarity bounds the radius separately. This is an exact law on the rotational slice, not a proof of an unrestricted multiple-pair optimum.

**Receipt.** The integer replay checks the polynomial upper envelope used to pay for the single unmatched imaginary phase. The cosh and sine inequalities proving passage at all t are analytic. Run with Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
// Exact polynomial positivity gates used for t²=u and v=u(1−u).
for(let h=1n;h<=63n;h++){
 const n=h+2n;
 ok(h*(3n*h+8n)>=11n&&11n>10n,"real/imaginary budget");
 ok((h-2n)**2n+1n<=n*n,"negative real-part budget");
 for(let H=2n;H<=37n;H++)for(let u=0n;u<=H;u++){
  const v=u*(H-u),D=H*H,B=n*D-2n*h*v;
  ok(B>=0n&&B*B+10n*v*D<=n*n*D*D,"squared envelope");
 }
}
```
