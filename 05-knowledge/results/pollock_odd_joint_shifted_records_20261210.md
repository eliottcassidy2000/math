# Odd Pollock records compete already at 5

Write T(N) for the singular series of five tetrahedral summands and O(N) for that of seven octahedral summands, in the unrestricted centered-index convention. These are bounded arithmetic weights, not representation counts. This note finds a strict obstruction to attaining their standalone records together, and an explicit finite prime-depth test for their shifted joint records.

For unshifted targets and every p≥5 the extrema of the local product T_p O_p, and of the local ratio T_p/O_p, are attained and detected modulo p³. The primewise joint optimum at 5 for the product is

    M_5(T O) = (7/5) · (391157/390625),

whereas the product of the two standalone maxima there is (7/5)·(397285/390625). In particular, if U_T and U_O denote the standalone singular-series records, then

    sup_(N≥1) T(N)O(N) ≤ (391157/397285) U_T U_O < U_T U_O.

The same factor bounds how close both normalized readings T(N)/U_T and O(N)/U_O can simultaneously come to one, by bounding their minimum. These are genuine joint restrictions even though the local series for each individual arity is everywhere positive.

## Exact prime cutoff for a pair of unshifted targets

Use the [critical-box formulas](pollock_odd_local_depth_and_extrema_20261210.md). At p≥5, a tetrahedral critical target K_h has square h²/243 for h=±1,±3,±5; an octahedral critical target L_k has square −2k²/243 for k=±1,±3,±5,±7. If two centers coincide mod p², p² divides h²+2k². Among the twelve positive pairs, the only such factor for p≥5 is 5²|75 at h=k=5, and there are no tetrahedral critical points at 5 since 3 is nonsquare there. This proves that the critical centers of the two systems are pairwise **different modulo p²**, including cross-family collisions mod p. For an additional check, the only primes allowing a cross-family collision already mod p are 11, 59, 107: take the prime divisors of the twelve sums and retain those where both 3 and −6 are squares.

Fix a first-digit target. Both systems have a constant nonsingular baseline. At the second digit at most one joint critical center is live, so across that whole second-digit class only one system can vary, while the other really is constant. An unused second digit exists: at most one tetrahedral center and at most two octahedral centers occur in any first digit, and p≥5. The extrema of the surviving quadratic factor in a live class occur at favorable or unfavorable unit residuals at the third digit. This is because in odd rank s=2m+1≥5 those two values are 1±p^(-m), while any nonunit residual has strictly intermediate density by the recursion ρ=1−p^(1−s)+p^(2−s)ρ(u/p²) on the divisible branch (or just the constant on valuation one). At depth one for the quadratic count, the zero residue has density 1, also strictly intermediate. Both global extrema of either product or ratio thus agree with the extrema of the finite depth-three readout, despite pointwise convergence sometimes requiring deeper digits. The same holds for T_p^a O_p^b for fixed real a,b, since within a live class only one positive factor varies.

## Shifted local and global records

For an integer t, compare T(N) and O(N+t), keeping both arguments positive. At p≥5 every cross-family coincidence to depth d has

    p^d divides R_(h,k)(t),
    R_(h,k)(t) = (243 t²+h²+2k²)²−972 t² h².

Indeed the two monic equations for N have roots ±K_h and −t±L_k; their resultant is R_(h,k)(t)/243². One pair of roots congruent modulo p^d forces that valuation on the product of the four cross differences. All remaining terms are p-adic integers in a splitting ring, and their valuations are nonnegative. The integer R_(h,k)(t) is always positive: it is the product of ((sqrt(243)t−h)²+2k²) and ((sqrt(243)t+h)²+2k²). If r_p=max_(h,k) v_p(R_(h,k)(t)), all centers of both families are different mod p^(D+1), where D=max(1,r_p); within a single family use the first/second digit separation from the earlier note.

Consequently extrema of the shifted local product and ratio are attained in classes modulo p^(D+3). For each class mod p^(D+1) away from the centers, all densities are constant. On a center class only one quadratic density varies. Its candidate extrema can be taken to have distance to that center of valuation either D+1 or D+2. To see this, let c=1−p^(1−s), λ=p^(2−s), and H=c/(1−λ). With a fixed parity of the residual valuation, the successive allowed densities are H+λ^j(V−H), where V is one of the two unit ordinates or the fixed valuation-one ordinate. These sequences run monotonically towards H. The earliest even-distance annulus gives values on both sides of H, so a later annulus or the center itself cannot improve on the first allowed annulus of each parity. One more digit chooses the character of the residual unit. Finite truncations give no larger or smaller extrema either: an unresolved terminal mass has density 1 at quadratic depth zero, or 1 at an unresolved zero residue at depth one, and thus interpolates between the available terminal extrema. Equivalently one may compute the finite class means, since all pointwise extrema are already constant on a class at the stated depth.

Only finitely many primes are exceptional for a fixed t. At all other p≥5 the depth-three argument applies unchanged; at 2 the octahedral factor is 1 and the tetrahedral factor only sees mod 4; at 3 both are 1. For either product or ratio, take its local maxima at primes up to y, prescribing the maximizing finite classes by CRT. Their joint modulus is at most a t-dependent constant times (product_(p≤y) p)³. Thus for any large interval of H positive eligible targets, y can be a fixed small multiple of log H. The remaining factors are uniformly 1+O(p^(-3/2)), by the five- and seven-slot Weil bounds and their controlled critical corrections. It follows that the exact limiting global sup and inf are the products of their **joint** local extrema, with errors O_t((log H)^(-1/2)) in reaching them in each interval. In particular the optimization cannot give the product of marginal records in general.

## The obstruction at 5, with direct replay

The five-tetrahedron histogram is (3,1,0,0,1) mod 5; its fivefold convolution divided by 5⁴ gives (7/5,28/25,17/25,17/25,28/25), unchanged at all depths. The seven-octahedron maximum by first digit, over denominator 5⁸, is (391157,397285,389596,389596,397285). The largest local product occurs on the zero digit, but the standalone octahedral maximum occurs only on digits ±1. The largest possible normalized minimum is the same ratio 391157/397285: on digit 0 the tetrahedral reading is one and the other is at most that ratio; elsewhere the tetrahedral reading is ≤4/5.

~~~js
for(const [slots,A,B,D,expected,scale] of [
  [5,1,-1,6,[35n,28n,17n,17n,28n],25n],
  [7,2,1,3,[391157n,397285n,389596n,389596n,397285n],390625n]
]){
  const p=5,q=125,mod=x=>(x%q+q)%q;
  const inv=Array.from({length:q},(_,i)=>i).find(i=>mod(i*D)===1);
  const hist=Array(q).fill(0n);
  for(let x=0;x<q;x++)hist[mod(mod(A*x**3+B*x)*inv)]++;
  let c=Array(q).fill(0n); c[0]=1n;
  for(let j=0;j<slots;j++)
    c=c.map((_,i)=>c.reduce((v,x,r)=>v+x*hist[mod(i-r)],0n));
  const denom=BigInt(q)**BigInt(slots-1);
  for(let i=0;i<p;i++){
    const m=c.filter((_,j)=>j%p===i).reduce((a,b)=>a>b?a:b,0n);
    if(m*scale!==expected[i]*denom)throw Error([slots,i].join(" "));
  }
}
~~~

The project’s [four-slot competing record result](https://github.com/eliottcassidy2000/math/blob/12be66a569e442d532bb649c4b22ccebccd3f52a/05-knowledge/results/pollock_competing_solid_local_records_exact_20261210.md) pays at infinitely many primes for divergent first-order terms. Here the obstacle is already visible at one small prime, and a finite resultant controls every collision caused by a fixed target shift. This proves no new positive-integer representations.
