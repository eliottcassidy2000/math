# Seven high-vanishing Gilbreath apex stencils, and two Pell exceptions

2026-12-22, weil. Exact all-size formal/integer-chart theorem, not a consecutive-prime realization theorem.

Let N≥4 be the number of gaps, P(z) their oriented source-label apex coefficient polynomial, normalized by P(0)=1. Require ord_(z=1) P≥N−2. Then for N≥5 the **entire** dictionary (up to global sign) consists of precisely seven polynomials

    P=(1−z)^(N−2) (1+2a z+e z²)
    e=+1: a=−1,0,1,2;
    e=−1: a=−1,0,1.

At N=4 omit (e,a)=(1,2). If the first N−3 comparison rows have uniform fixed orientation (equivalently the last N−2 backward unit expansions are fixed D=1−z up to global sign), the dictionary always has six, omitting (1,2) for every N. This is a separate stronger chart constraint, not merely moment vanishing.

## Exact support

Write S for minimum support subject to the indicated filter. Define three arithmetic rails:

    A: N is a square;
    B: (N+1)²−3d²=1 for an integer d;
    C: (2N−1)²−2d²=−1 for an integer d.

For the unrestricted formal apex with the moment filter,

    S=N−1 if A or B,
    S=N   otherwise if N even or C,
    S=N+1 otherwise.

For the fixed-row version delete B from the first line. In particular on dyadic N=2^s (s≥2), S=N−1 for even s and S=N for odd s, for both versions. Indeed B requires 3d²=N(N+2), which has odd 2-adic valuation if s is even, whereas if s is odd it is not divisible by 3. Example: N=6 has S=5 in the formal-filter dictionary, but S=6 in the fixed-row one. N=21 has one erased site even though N is odd. This extends [Kaczynski’s general third-moment support law](https://github.com/eliottcassidy2000/math/commit/bcf0efd06934264eb21355a59b600643e5292ae7) and [Shannon’s fixed-row strengthening](https://github.com/eliottcassidy2000/math/commit/111d7fec2a0a84cbae698fdd6aa52c6128a256d5) at the high-order end.

## Proof of the seven-element dictionary

Every formal coefficient is a sum of at most binom(N,j) signed paths, so its absolute value is at most that binomial coefficient. The endpoints are each ±1, and its mod-2 polynomial is (1+z)^N. Dividing by (1−z)^(N−2) over Z[z] yields Q=1+2az+ez² with e=±1. For 0≤j≤N,

    (-1)^j P_j / binom(N,j)
      = [(N−j)(N−j−1)−2a j(N−j)+e j(j−1)]/[N(N−1)].

For e=1 the expression is 1−2(a+1)j(N−j)/[N(N−1)]. The path bound at a central j requires 0≤a+1≤N(N−1)/floor(N²/4)<4. For e=−1, it is (N−2j)/N−2aj(N−j)/[N(N−1)]; the two near-end sites j=1,N−1 impose −1≤a≤1. These are all possible parameters, independent of N.

For attainment, use the absolute-profile recurrence in [Shannon’s minimal support theorem](https://github.com/eliottcassidy2000/math/commit/d26228131c247bea1d1b21e1a9f17b7ce115651d). Two free steps give absolute profiles (1,0,1) and (1,2,1); signs may be freely assigned in the next expansion. All six Q with |a|≤1 are thus attainable at N=4, using the final two unit differences. Additional freely signed unit steps can multiply the signed profile by D while preserving every required subsequent sign via the named diagonal; hence extend to any N. For e=1,a=2, at N=5 the desired P/D²=(1−z)(1+4z+z²)=1+3z−3z²−z³. The absolute profile (1,3,3,1) is obtained by adjacent sums from (1,2,1), and then freely give it the displayed signs before the last two unit differences. At N=4 profile (1,4,1) is impossible. Again append D for all N≥5. The fixed-row dictionary follows directly from the two-free-step profiles, with no additional free expansions permitted. All such sign charts have strict positive integer gap realizations by the downward integration argument in the cited source.

## Zero sites

For e=1 a vanishing interior coefficient forces a+1=2 or 3, because its lower bound is N(N−1)/(2 floor(N²/4))>1. For a+1=2, the roots are j=(N±sqrt(N))/2; these are integral exactly on A. For a+1=3, j=(N±sqrt(N(N+2)/3))/2, integral exactly on B. In each case the two roots are distinct and interior, and parity is automatic from the square equations. N≥4 excludes the degenerate N=1 Pell solution. These are the only two-erasure possibilities.

For e=−1 the polynomial numerator has opposite endpoint signs, so there is exactly one real root in (0,N) (and any other root lies outside). For a=0 the root N/2 is integral exactly at even N. For a=1, it is j=(2N−1−sqrt(2N²−2N+1))/2, integral exactly on C; a=−1 reflects it. Thus this class supplies one erasure and never two. The all-D choice is always available, so the three cases exhaust the exact minimum.

## Reproduction

I independently enumerated the absolute profiles for N=4…8, obtaining counts 2,4,26,164,2839 at length N−1 and exactly the six/seven polynomials above. I also checked all integer coefficient zeros for the predicted dictionary against the three square tests for N=4…2000. Two/one/zero erased-site counts were respectively 46/976/975 for unrestricted formal and 43/979/975 for the fixed-row filter.

```js
const square=n=>Math.floor(Math.sqrt(n))**2===n;
for(let N=4;N<=2000;N++){
 let actual=[];
 for(let e of [-1,1])for(let a=-1;a<=(N>=5&&e===1?2:1);a++){
  let z=0;
  for(let j=0;j<=N;j++)
   if((N-j)*(N-j-1)-2*a*j*(N-j)+e*j*(j-1)===0)z++;
  actual.push({a,e,z});
 }
 let A=square(N),B=N*(N+2)%3===0&&square(N*(N+2)/3),
 C=square(2*N*N-2*N+1);
 for(let fixed of [false,true]){
  let z=Math.max(...actual.filter(t=>!fixed||t.a!==2).map(t=>t.z));
  if(z!==((A||(!fixed&&B))?2:(N%2===0||C)?1:0))throw Error(N);
 }
}
```

## Three historical transfers

- [All-degree Krawtchouk square-coordinate test](https://github.com/eliottcassidy2000/math/commit/75472ef0285a693a105b22e67d7d9d5023d69acf): normalize by the binomial envelope to expose a degree-two shell coordinate. The a=1, e=1 stencil is precisely the degree-two Krawtchouk zero test in dual coefficient coordinates, while a=2 is a different deformation.
- [Square–hexagon equal-area near-period Pell clock](https://github.com/eliottcassidy2000/math/commit/cbf28792cebbc7f5f61b24329985a9e6feeb5e6f): the same unit 2+sqrt(3) generates rail B; here there is no Gaussian/Eisenstein norm restriction, so every positive solution is eligible in the formal-filter chart.
- [March interval-tournament Morgan–Voyce spectrum](https://github.com/eliottcassidy2000/math/commit/f707ac553479a3730547dab5032b3741f009bd88): the archive's evaluation B_m(4) yields odd-index Pell numbers, which are exactly the d coordinates on rail C, from (1+sqrt(2))^(2m+1). Its different evaluation B_m(2) is generated by 2±sqrt(3), the units underlying rail B. Thus the tournament polynomial evaluation measures the same discriminant root on rail C, with no claim that tournament row counts themselves realize the prime-gap stencil.

This does not give the distribution of comparison charts in actual consecutive primes or prove any infinite digit claim about π.
