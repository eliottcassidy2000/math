# A marked Collatz rail is a chain of shared twin sandwiches

The [two-sided rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) starts at h=4^j3^k t for j forward and k backward moves, with L=j+k. Its L+1 centers are h_s=4^(L−s)3^s t for s=0,…,L, with the specified initial parameter at s=k. The modulus pair in row s is 8h_s±1, and its entry pair is 6h_s±1. Now impose a stronger condition: **every number in both signed pairs in every row is prime**. This is a screening problem, not a claim that a Fermat offset must satisfy those primality conditions.

## The literal overlap and the wheel

Since 6h_s=8h_(s+1), the chain asks for just L+2 distinct twin sandwiches, not 2(L+1). Their midpoint coefficients are
```
A_s = 8·4^(L−s)·3^s for s=0,…,L, and A_(L+1)=6·3^L.
```
The offsets ±1 keep their names across each overlap. This uses the same ternary **live-vertex** condition as the [old 2,4,8 versus 6 stencil](https://github.com/eliottcassidy2000/math/blob/bf067822df42e90063c3f32f06a6a412b9716527/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md): at 3 just the first midpoint coefficient is a unit, and that forces t≡0 mod 3 for both flanks to be prime. The marked small exception at midpoint 4 is not an exception on this rail.

For p≥5 let d_p be the order of 3/4 in F_p^×/{±1}. The two roots t=±A_s⁻¹ are named by the two signed flanks. The forbidden classes across the whole chain number exactly 2·min(L+2,d_p). Thus a prime forces t≡0 mod p precisely when d_p=(p−1)/2≤L+2. In particular p=5 is already forced, p=7 never saturates (3/4=−1 there), p=11 first saturates at L=3, and p=17 first at L=6. A saturating prime satisfies p≤2L+5. For L≥1 all flanks at positive t are >2L+5, so the condition “equal to p” cannot be an exception to the wheel. For L=0 the only possible small equality on a saturated wheel is 6t−1=5 at t=1, already excluded by the mod-3 test. Consequently every surviving positive t is divisible by
```
W_L = 3 · product over p≥5 with d_p=(p−1)/2≤L+2 of p.
```
The wheel criterion is exact for these divisibility tests. It makes no prediction that enough of the remaining forms are prime.

For the [full offset square sieve](https://github.com/eliottcassidy2000/math/blob/58b01f230b58b6873700d5e35544bcbbb8dfda99/research/fermat-offset-full-square-larger-sieve-and-collatz-addresses.md), let D=4^j3^k and write h=DW_L u. In an H-window in h, set X=H/(DW_L) and E=exp(Σ_(p|W_L) log(p)/p). Skipping the primes dividing DW_L costs at most 2 log E plus an absolute constant in the larger-sieve denominator. Choose the prime cutoff Q=C E√X for X≥2, with one absolute C. Exactly as in the unconstrained argument, this gives **O(1+E√X)** possible square offsets, uniformly in the Fermat rung and interval position. The additive term covers X<2. By the prime Mertens bound E≪L+2. This is a quantitative conditional thinning of the rail, not an assertion about the actual squares' primality frequency.

## Where nine-fourths is literal, and where it is not

The [December quarter-trace computation](https://github.com/eliottcassidy2000/math/blob/906e94b244fe095e51c7e7634576aa872154549b/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md) keeps the affine carry when two different Collatz words have multiplier 3/4. On the present marked h-coordinate, with the sign fixed before recentering, the affine matrix is R=diag(3/4,1). If U=diag(4,1) is the two-binary-digit dilation, then UR²=diag(9/4,1); equivalently one ternary dilation followed by R has the same matrix. Two forward steps alone give 9/16, not 9/4. This is an exact relation of marked integer-rate carriers with divisibility guards; it supplies neither a tensor rank reduction nor an exponent bound for the [matrix-multiplication manuscript](https://github.com/openai/math/tree/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026).

The check below replays all forbidden-residue counts through L=40 and primes p≤103.

```js
function ord(p){let g=3;for(let c=1;c<p;c++)if(4*c%p===1){g=3*c%p;break;}let x=1;for(let d=1;d<p;d++){x=x*g%p;if(x===1||x===p-1)return d;}throw Error(p);}
const primes=[];for(let p=2;p<=103;p++)if(primes.every(q=>p%q))primes.push(p);
let checks=0;const wheels=[];
for(let L=0;L<=40;L++){
 const W=[3];
 for(const p of primes.filter(x=>x>=5)){
  const mod=n=>Number(n%BigInt(p)),A=Array.from({length:L+2},(_,s)=>8n*4n**BigInt(L+1-s)*3n**BigInt(s)/4n);
  const zeros=Array.from({length:p},(_,x)=>x).filter(x=>A.some(a=>[1,p-1].includes(mod(a)*x%p))).length;
  const d=ord(p);if(zeros!==2*Math.min(d,L+2))throw Error([p,L,d,zeros]);
  if(zeros===p-1)W.push(p);checks++;
 }
 if(L<=16)wheels.push([L,W]);
}
if(checks!==1025)throw Error(checks);
```
