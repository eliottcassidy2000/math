# Fifth-split Collatz: depth-35 paired descent and all-band merger exclusion

December 18, 2026. **Exact conditional shape exclusion, not a proof of Collatz.** Starting from the named first-band target-adjacency chart in [the depth-30 peer replay](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md), put
`m=25339+24576t, p=45217+49152t=2m-5461, t>=0`.
Both are mandatory odd sites of the same putative cycle, with minimum m. Use the standing verified-minimum input m>=M=2^64 (conditional on that external descent input, as in the earlier [rotation budget](https://github.com/eliottcassidy2000/math/blob/a059e6b797cc901171a9b5a9326f532f1407358a/research/fermat-collatz-primitive-itinerary-exit-anchored-rotation-budget.md)). 

## 1. Descent: five more bits, constant-depth memory

Process the affine cylinders in depth-first, not breadth-first, order. A probe b+a*s with original minimum B+M0*s and least s=s0 allowed by the minimum cutoff is excluded if a<=M0 and b+a*s0<B+M0*s0. This remains true for every larger s. Continue deterministic shortcut updates until the slope is odd; then branch into s=2s' and s=2s'+1. Retain both probes and the original minimum. The cutoff does not change the earlier observed counts through depth 30. New exact counts:

| parameter depth | surviving cylinders |
|---:|---:|
| 30 | 1,576,791 |
| 31 | 3,153,582 |
| 32 | 5,270,069 |
| 33 | 7,904,661 |
| 34 | 15,809,322 |
| 35 | 26,369,664 |

Thus 99.923254% of residue classes modulo 2^35 are certified impossible in this chart, improving 99.8531% at depth 30. The remaining cylinders are not witnesses. The smallest surviving residue is 152 (not a certified surviving actual minimum).

```js
function run(D,lower=0n){
const cnt=Array(D+1).fill(0), mins=Array(D+1).fill(Infinity);
const advance=(b,a,B,M,s)=>{for(;;){if(a<=M&&b+a*s<B+M*s)return null;if(a&1n)return [b,a];if(b&1n){b=(3n*b+1n)/2n;a=3n*a/2n}else{b/=2n;a/=2n}}};
function dfs(d,B,M,p,a,q,b,u){const s=B>=lower?0n:(lower-B+M-1n)/M;
let P=advance(p,a,B,M,s);if(!P)return;let Q=advance(q,b,B,M,s);if(!Q)return;
cnt[d]++;mins[d]=Math.min(mins[d],u);if(d===D)return;
dfs(d+1,B,2n*M,P[0],2n*P[1],Q[0],2n*Q[1],u);
dfs(d+1,B+M,2n*M,P[0]+P[1],2n*P[1],Q[0]+Q[1],2n*Q[1],u+2**d);
}
dfs(0,25339n,24576n,25339n,24576n,45217n,49152n,0);
return {cnt,mins};
}
const r=run(35,2n**64n);
if(r.cnt[30]!==1576791||r.cnt[35]!==26369664||r.mins[35]!==152)throw Error("replay");
```

## 2. A genuinely different test: two disjoint odd trajectories across *all* bands

Write A_i,B_j for the accelerated odd orbits from m,p, respectively, and a_i,b_j for cumulative halving exponents. Until a descent below m,
`A_i=m*3^i/2^a_i * E_A(i)`, `B_j=p*3^j/2^b_j * E_B(j)`,
where E is the product of (1+1/(3x)) over the preceding odd sites. If either orbit descends the chart already fails. For a meeting,
`R=3^(j-i)*2^(1+a_i-b_j) = E_A(i)/[(1-5461/(2m))*E_B(j)]`.
If i,j<=11349 and m>=2^64, the right side lies within 10^-12 of 1, since each log E is between zero and 11349/(3m). Exact power comparison for 1<=|j-i|<=11349 shows every such dyadic-ternary ratio differs from 1 by more than 1/(2*10^6). The closest scale in the tested range is 665 odd steps, with 3^665 / 2^1054 - 1 about 0.000043655 (the code checks both adjacent powers, not a floating logarithm). Thus a meeting requires i=j=n and b_n=a_n+1. Then
`log E_B(n)-log E_A(n)=-log(1-5461/(2m))>5461/(2m)`.
The crude bound n/(3m) already rules out n<=8191.

### The 144 and 1440 rotation clocks

A stronger exact cap works even when the trajectory rises into arbitrarily many dyadic bands: since every x>=m, put theta=frac(log2(x/m)), so m/x<=2^-theta. A backwards run of l odd sites has theta_{l-1-d}=frac(z-d log2(3)-eta_d), with 0<=eta_d<=l/(3m log2(2)). Removing this nonnegative eta can increase the reciprocal bound by at most exp(l/(3m))<=1+l/M. Thus the upper envelope for the sum of m/x over any l consecutive odd sites is

`V_l=(1+l/M)* max_{0<=z<1} sum_{d=0}^{l-1} 2^(-frac(z-d log2(3)))`.

There is no upper-band hypothesis. The maximum is attained at one of the l rotation cuts. Rational upward-rounded evaluation gives V_144<=104.763320995615 and V_1440<=1040.032858265067. Using 1440 blocks and a final remainder alone excludes all n<=11341; allowing any block size up to 1440 yields a min-plus cap D_n and rules out every n<=**11349**. At n=11349, one minimizing partition uses one 665-block, seven 1330-blocks and one 1374-block; D_n<=8191.452424301207<8191.5. The next bound is 8192.164338363751 (rounded). The exact gap is therefore a cutoff of this certificate, not a claimed achievable collision.

```js
const L=1440,S=10n**28n,M=2n**64n,ceil=(a,b)=>(a+b-1n)/b;
let P=[1n];for(let i=1;i<=L;i++)P.push(P[i-1]*3n);
let bits=P.map(p=>BigInt(p.toString(2).length-1));
let a=[0n],b=[0n];for(let i=0;i<L;i++){
 a.push(a[i]+ceil(S*(1n<<bits[i]),P[i]));
 b.push(b[i]+(i===0?S:ceil(S*P[i],1n<<(bits[i]+1n))));
}
let V=[0n];for(let l=1;l<=L;l++){
 let v=0n;for(let j=0;j<l;j++){let w=a[j+1]+b[l-j]-S;if(w>v)v=w}
 V.push(ceil(v*(M+BigInt(l)),M));
}
let D=[0n];let stop;
for(let n=1;n<=11500;n++){
 let best=null;for(let q=1;q<=Math.min(n,L);q++){
 let x=D[n-q]+V[q];if(best===null||x<best)best=x;
 }D.push(best);if(2n*best>=16383n*S){stop=n;break}
}
if(stop!==11350)throw Error("cap");
let p=1n;for(let r=1;r<stop;r++){
 p*=3n;let q=1n<<BigInt(p.toString(2).length-1);
 if((p-q)*1000000n<=q||(2n*q-p)*1000000n<=p)throw Error("scale");
}
```

Therefore if neither named probe descends, their first 11350 odd sites (indices 0..11349) are disjoint, not merely different at the same time. In the hypothetical primitive cycle this also forces at least 22700 distinct odd sites in these two windows. Global period bounds are far stronger; the new result is a *local* no-meeting certificate with arbitrary intermediate heights.

### A quantitative imbalance obligation after the fence

For any same-odd-count meeting with n<=10^6, the prefix exponent difference b_i-a_i must be at least 2 at **at least 8192** aligned indices i<n. Indeed A_i/B_i=2^(b_i-a_i-1)*(1-5461/(2m))^-1*E_A(i)/E_B(i). The scalar factor after the power of two differs from 1 by less than 10^-10 under m>=2^64 and i<=10^6. If b_i-a_i<=1, the positive part of log[(1+1/(3B_i))/(1+1/(3A_i))] is <=10^-10/(3m); at other indices it is <=1/(3m). Summing must exceed 5461/(2m). The total error from unmarked indices is less than 10^-4/(3m), so 8191 such indices cannot suffice. This marks where the two orbits must spend their displacement; it is stronger than a mere word length count but does not guarantee a descent.

## 3. Historical numerical bridges

- [March 14 S71e](https://github.com/eliottcassidy2000/math/commit/5bcc7ebe62f460e4aa72673f31bf336915da6b26) introduces cubic directed-cycle packing evaluation at 2,3,4 and the next coefficient extraction at 5, with determinant 1440. For the 4x4 evaluation matrix A_ij=x_i^j, x_i=2,3,4,5, j=1..4, exact determinantal divisors 1,2,12,1440 give Smith list (1,2,6,120). Thus the kernel sizes at moduli 144 and 1440 are respectively 288 and 1440: the additional ambiguity is exactly one mod-5 direction, represented by X(X-2)(X-3)(X-4) modulo 5. The extra dyadic digit adds no kernel because all 2-primary invariant factors already divide 16. This is a true cross-modulus comparison, not a claim that the rotation clock is the same matrix.
- [March 16 labeled tournament census](https://github.com/eliottcassidy2000/math/commit/3e376f8fb25656b0d7b2dd0aa73e528b50413262): H=23 splits into 1440 labeled tournaments each at beta1=0 and beta1=1. Keeping the second name exposes two equally sized but different classes; similarly neither descent probe may be forgotten during a cylindrical split.
- [Petersen quarter-phase cap 144](https://github.com/eliottcassidy2000/math/commit/b9cd08d7f8eb0035949191e5927f56954004bbe1): actual dual-rail modular multiplication tables give all 15 edge supports and paired calibrations, with 16 raw reads correcting one error. That construction has a literal wrap cap 144 from 4*2124/59. Here the 144 clock controls normalized reciprocal height and the 1440 clock lengthens the exact rotation envelope; the common transferable mechanism is retaining the named phase while enforcing a cap, not identifying its counts.

Next test: combine this geographically unrestricted no-meeting fence with the exact two-probe survivor tree, and track the mandatory 8192 skewed positions through the 1440-block ports. None of these finite tests rules out the remaining fifth-split residue cylinders or arbitrary Collatz cycles.
