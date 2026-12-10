# Erdős #7: force 7, 11 and 13 in the shallow-tower case

**Status: PROVED restricted divisibility with an integer certificate.**
Let Q be the least common multiple of a finite distinct odd covering
system with moduli greater than one. If v₃(Q)≤2 and v₅(Q)≤1, then
**7·11·13 divides Q**, with no restrictions on the number of later
primes or any of their exponents. Combined with the
[known necessity 45|Q](https://arxiv.org/abs/2611.15110), this gives
45045|Q in the stated case. The shallow-tower restriction is essential
to the argument; [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7)
remains OPEN.

## Use all allowed primes as the hostile support

Use the [seed normalization and conditional distortion bound](erdos7_33_prime_exclusion_shallow_towers_erdos_20261210.md).
With fixed prime-indexed thresholds δ_p, c_p=(1−δ_p)^(-1), the stage
loss is at most c_p E[Z H(δ_p/Z)], with Z=V/(p−1) and V the
product of 1+T_q over earlier allowed primes q≥7. Here
P(T_q≥e)=c_q/q^e and H is the [exact seed hinge envelope](erdos7_nine_by_five_exact_hinge_erdos_20261210.md).
For a covering the sum of the actual losses is at least one.
If s is a missing prime, overcount by including *all* primes q≥7
except s: adding an earlier independent factor ≥1 can only increase
the envelope at any existing stage, and the newly added stage
is nonnegative. The three cases s=7,11,13 can therefore be certified
separately with unrestricted support and depth.

## The tail is cubic, and the mass cut at each finite stage is charged

On t≥0 we have t²H(t)≤80/27. Check the successive affine pieces
using their endpoints and the single critical point of t²(A−Bt)
when it lies in the piece; equality occurs at t=8/3. Hence

    c_p Z H(δ_p/Z) ≤ (80/27)c_p Z³/δ_p².

The first-moment bound c_p Z H(0) is also valid. In the finite
calculation use δ=0.30 for p<25, 0.35 for 25≤p<2000, and
0.45 thereafter through Y=100000. Track pointwise lower masses of
paths with T_q≤7 and V≤512 by downward fixed-point rounding;
separately round the full first and third moments upward. The exact
factors for the respective moments of 1+T_q are

    1+c_q/(q−1),
    1+c_q(7q²−2q+1)/(q−1)³.

These follow by summing the geometric tail against successive
increments of (e+1) and (e+1)³. To bound the omitted paths, subtract
the kept first and third moments from the full upper moments and
use the cheaper of the two valid bounds above. No comparison
probability is lost without a compensating moment charge.

Beyond Y set δ=1/2, so C=640/27 is the coefficient in the cubic
bound C E[V³]/(p−1)³. The multiplier for the third moment at such
p is at most 1+15/(p−1), since (p−1)²·15≥2(7p²−2p+1).
For J=π(Y), b=J−1, and ℓ=9≤log b, the
[Rosser tail estimate, Dai–Li–Li–Yi Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2)
bounds the remaining sum by C E[V_Y³]/(b² ℓ²(2ℓ−15+3)),
where V_Y includes all permitted primes through Y. For clarity,
write m=j−1; Rosser gives p_j−1>m log m. The moment growth
from stage J+1 to stage j is at most (log m/log b)^15 by
integral comparison of Σ1/(m log m). Sum the resulting bound
on m^(−3)(log m)^12 using the integral from b to infinity,
and use (log b+u)^12≤(log b)^12 exp(12u/log b) after substituting
m=b exp(u). This yields the stated tail estimate, which decreases
when log b is replaced in the denominator by its lower bound ℓ
in the sense that the resulting bound is weaker but still valid.
The integer sieve gives b=9591 and e^9<(11/4)^9<b.

## Exact reproduction

The program returns [missing prime, finite upper bound, infinite
tail upper bound, total upper bound] in units of 10^(−24).
The totals rounded up to six decimals are 0.562125, 0.894374,
and 0.987924 respectively, all strictly below one. Run with Node.js:

```js
const Y=100000, M=512, E=7, W=10n**24n;
const composite=new Uint8Array(Y+1), primes=[];
for(let x=2;x<=Y;x++) if(!composite[x]){
 primes.push(x);
 if(x*x<=Y)for(let j=x*x;j<=Y;j+=x)composite[j]=1;
}
if(primes.length!==9592)throw Error('prime sieve');
const b=BigInt(primes.length-1);
if(11n**9n>=b*4n**9n)throw Error('log lower bound');
const cd=(n,d)=>(n+d-1n)/d;
const lines=[[42n,17n,16n],[39n,14n,16n],[23n,6n,16n],
 [20n,5n,17n],[14n,3n,17n],[6n,1n,17n]];
function run(missingPrime){
 let V=new Map([[1,W]]), m1=W,m3=W,total=0n;
 for(const pp of primes) if(pp>=7&&pp!==missingPrime){
  const p=BigInt(pp), h=pp<25?300n:pp<2000?350n:450n, c=1000n-h;
  const s=p-1n;
  let keep1=0n,keep3=0n,score=0n;
  for(const [r,w] of V){
   const x=BigInt(r);keep1+=x*w;keep3+=x*x*x*w;
   let top=0n;
   for(const [a,l,u] of lines){const v=u*(1000n*a*x-l*h*s);if(v>top)top=v;}
   score+=w*top;
  }
  if(keep1>m1||keep3>m3)throw Error('moment bounds');
  const first=cd((m1-keep1)*42000n,17n*c*s);
  const third=cd((m3-keep3)*80n*1000000000n,27n*c*h*h*s**3n);
  total+=cd(score,272n*c*s)+(first<third?first:third);
  const den=c*p**BigInt(E+1), w=[(c*p-1000n)*p**BigInt(E)];
  for(let e=1;e<=E;e++)w.push(1000n*s*p**BigInt(E-e));
  const N=new Map();
  for(const [r,v] of V)for(let e=0;e<=E;e++){
   const j=r*(e+1);if(j<=M)N.set(j,(N.get(j)??0n)+v*w[e]);
  }
  V=new Map();
  for(const [j,v] of N)if(v>=den)V.set(j,v/den);
  m1=cd(m1*(c*s+1000n),c*s);
  m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
 }
 const tail=cd(640n*m3,27n*b*b*81n*6n);
 if(total+tail>=W)throw Error('over budget');
 return [missingPrime,total.toString(),tail.toString(),(total+tail).toString()];
}
const ans=[7,11,13].map(run);
console.log(JSON.stringify(ans));
```

This is a divisibility result, not the assertion that the full
shallow class is empty. The summation with all three early primes
allowed is not certified below one by this schedule.
