# Both affine signs sharpen the dyadic residual matching

For C=32u² with gcd(u,6)=1 the integer height obeys
```
H_C(r) ≥ (24/19)² r² − O_u(r^(3/2)).
```
This improves the leading lower coefficient 25/16 from [the single-sign path family](https://github.com/eliottcassidy2000/math/blob/12c09e1b634b6ae18ddc4912e1dc722294685c8e/research/square_sum_fixed_center_v2_two_residual_matching_20261214.md#exact-residual-matching-density-the-coefficient-is-at-least-2516). Using both signs gives a residual matching of M/48+O_u(sqrt(M)) rather than M/80+O_u(log M), before adding the existing 3M/16 main bank. The two-sign matching count is exact for this particular residual affine graph, not for the full conflict graph. The larger error means the improvement is asymptotic.

## One outgoing and one incoming, even with two signs

On the residual roots 8A,8B, with A,B both odd, use
```
A=(3B+ε5u)/4,  Z=(5B+ε3u)/4, ε∈{−1,1}.
```
These satisfy A²+B²−Z²=u². The condition that A be odd enforces 3B+ε5u≡4 mod 8. Since u is odd, the two signs occupy distinct B classes mod 8, hence there is at most one forward link. The integrality of Z follows from that of A by multiplication by 3 mod 4. In reverse, B=(4A−ε5u)/3 is integral for exactly one sign when 3∤A, for no sign when 3|A, and is odd whenever integral. This uses 3∤u. After excluding a fixed initial interval above 5u, every forward edge strictly descends. The union is therefore still a graph of disjoint paths.

## Count all strings in reverse

Put N=floor(M/8) and fix a lower cutoff J>5u. For each inverse depth j, precisely 2^j distinct classes modulo 3^j allow j inverse steps, before imposing the real cutoff. Proof by induction: the first sign selects one of the two nonzero classes mod 3. On that class, B=(4A−ε5u)/3 is an affine bijection from the remaining j−1 ternary digits to all possible j−1 digits of the child, since 4 is invertible mod 3^(j−1). Each of the two signs thus inherits 2^(j−1) classes. Oddness is preserved in either choice.

The inverse iterate equals (4/3)^j A + O_u((4/3)^j−1) uniformly over all sign words. Since inverse steps strictly increase above J, all intermediate labels stay in range iff the final label does. Thus one may count A from J to (3/4)^j N with only O_u(1) boundary error, independent of j. Among odd starts this gives the string count
```
E_j = N/(2·2^j) + O_u(2^j).
```
The matching number of a finite path graph is the alternating sum E_1−E_2+E_3−⋯, because a path of e edges contributes ceil(e/2). Its remainder after j terms is bounded by E_(j+1) (the finite string counts decrease). Truncating at floor(log₂N/2) gives N/6+O_u(sqrt(N)). Therefore the main and residual banks together give (3/16+1/48)M−O_u(sqrt(M))=(5/24)M−O_u(sqrt(M)) disjoint conflicts. An independent bank can use at most (19/24)M+O_u(sqrt(M)) roots. Invert M≤sqrt(H+C) for the height bound.

## Residual recursion for every dyadic valuation

Write the center as C=2s², s=2^e u, gcd(u,6)=1. For every e≥2 the original first bank works without alteration: b=4k−2s, use partner 3k+s for k odd, and 3k−4s for k≡2 mod 4. Each map is injective, their partner classes are odd and 2 mod 4, respectively, and every b is a multiple of 4. This gives 3M/16−O_s(1) disjoint edges and leaves exactly one source class wholly untouched, b≡−2s mod 16.

For e=2 that class is the odd-root sector of M/8 handled above. For e=3 it consists of all multiples of 16. Restrict b/16 to odd roots; the normalized constant is u² and the same matching gives M/96−O_s(sqrt(M)) extra edges. The total is 19M/96−O_s(sqrt(M)). If e≥4 the unused multiples of 16 carry a full copy of the root graph for parameter s/16 and cutoff M/16. Iteration gives an explicit lower bound for every fixed e. In matching units the density μ_e constructed satisfies
```
μ_0 = μ_1 = 1/4,   μ_2 = 5/24,   μ_3 = 19/96,
μ_e = 3/16 + μ_(e−4)/16   for e≥4.
```
The bases e=0,1 use [the sharp odd-parameter](https://github.com/eliottcassidy2000/math/blob/84c6a838703bb2130d266796ec41c7d02397eaca/research/square_sum_sharp_fixed_centers_twice_odd_square_20261214.md) and [switched-parity](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) affine banks. The recursion constructs μ_e M−O_s(sqrt(M)) disjoint conflicts, hence H_C(r)≥(1−μ_e)^(-2)r²−O_s(r^(3/2)). For example μ_4=13/64, giving a lower coefficient (64/51)² at C=512. No optimality of these full-graph bounds is asserted.

## Replay and archive transfers

```js
function residual(u,N) {
 let f=new Uint8Array(N+1), count=0;
 for(let a=(N%2?N:N-1); a>5*u+3; a-=2) {
  for(const s of [-1,1]) {
   const n=4*a-s*5*u;
   if(n%3!==0) continue;
   const b=n/3;
   if(b>a && b<=N && !f[b]) {
    const z=(5*b+s*3*u)/4;
    if(!Number.isInteger(z) || a*a+b*b-z*z!==u*u) throw Error("not a conflict");
    f[a]=1; count++;
   }
  }
 }
 return count;
}
for(const u of [1,5,7,11,13]) console.log(u,residual(u,1000000));
```
At N=10^6 the counts for u=1,5,7,11,13 are 166671,166665,166657,166655,166648.

- [Delayed Collatz annuli](https://github.com/eliottcassidy2000/math/blob/c4df976c25c6cbed94c74e1eb9ea9330c3bdcd82/05-knowledge/results/collatz_delayed_annular_invoices_20261013.md): retain the native path address while changing the real cutoff. Here inverse ternary digits stay exact while the cutoff shrinks geometrically.
- [Pisano and Paley clocks](https://github.com/eliottcassidy2000/math/blob/06339927b6704698f69acaed0120e943d319d3e4/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/PISANO_SWITCHING_CLOCK.md): scalar-quotient and full return clocks differ. Here freezing one sign too early discards genuine arrows even though the unmarked graph remains a collection of paths.
- [Fixed- and paired-slot metagraph factor](https://github.com/eliottcassidy2000/math/blob/a9d59e11e59eb0a24da2ecb38a45a834efa1a79f/05-knowledge/results/metagraph_slot_parity_matching_factor_20261202/README.md): match the remaining marked fibers separately; a whole dyadic sector is reserved before gluing.
