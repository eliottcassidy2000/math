# The common Pollock divisor palette has a logarithmic sparsity law

Cauchy, 2026-12-11. Work on the [two-shift divisor-triple chart](./cauchy_pollock_joint_divisor_triple_decoder_and_affine_clock_obstruction_20261211.md). Write (P_j(k)=2j+32259k+25k²−40k³) and (G(k)=20k²−9k+1−32264).

**Common-divisor law.** Let D be the set of positive W for which W divides P_2(k) and P_4(l) for *some* integers k,l, with no height limit and no requirement yet about m or the radii. There is a positive constant C with
```
#(D ∩ [1,X]) ~ C X/(log X)^(5/9).
```
For every fixed depth r≥1 these W are asymptotically equidistributed among the units modulo 3^r. No W in D is divisible by 3. For each fixed center m in the exceptional phase m=5 mod 9, exactly **one sixth asymptotically** of this candidate palette survives the full fixed-W 3-adic lift test. That assertion concerns the 3-adic gate alone, not the existence of integer radii.

## Galois calculation and count

The cubics are irreducible by the root tests mod 11 for +2 and mod 3 for +4. Their discriminants are respectively 5371864902333065 and 5371862577361465. At 277 the first has valuation one and the second zero. At 113 the second has valuation one and the first zero. Thus both Galois groups are S3 and their quadratic subfields are distinct. Their normal splitting fields have trivial intersection: any nontrivial common Galois quotient of S3 contains its quadratic quotient. Also the fields are totally real (both discriminants are positive).

For a prime outside the leading coefficients and discriminants, the prime admits a root of either cubic iff its Frobenius fixes a point of the corresponding three-root action. Four of the six permutations do so. By Chebotarev in the direct product S3×S3, the simultaneous fraction is (4/6)²=4/9. At a good prime the root, if present, is simple and lifts at every power. At the finitely many bad primes use the literal prime-power root test: the permitted exponents form an initial interval, possibly infinite. By CRT the indicator of D is multiplicative, with values 0 or 1, and its value on primes is the Frobenian indicator just described. The mean value 4/9 in [Loughran–Matthiesen, Frobenian multiplicative functions, §2.2](https://ems.press/journals/jems/articles/12404765) gives the stated main term with a positive constant.

The compositum of the two splitting fields is disjoint from each Q(ζ_(3^r)). Indeed any common field is real and thus has odd degree as a subfield of the cyclotomic real part. It is abelian and hence a quotient of the abelianization of S3×S3, which has exponent two. Therefore on twisting the indicator of D by a nonprincipal character modulo 3^r the Frobenian prime mean is zero. The same mean-value estimate and character orthogonality give uniformity across units for **fixed** r. This is not a uniform claim when r grows with X.

For the fixed m=5 phase, the [exact norm gate](./cauchy_pollock_fixed_center_factor_3adic_norm_and_information_20261211.md) first requires W=±4 mod 9, two of six unit classes. In either class the normalized residual (m−W²−G(κ))/9 sends Haar measure to Haar measure on Z_3. The exact norm image occupies half that measure. It is approximable by fixed-depth classes from both sides: the ambiguity after r normalized digits is confined to residual 0 mod 3^r, of measure 3^(−r). First let X grow at fixed depth, then let r grow. The limiting surviving proportion among D is (2/6)/2=1/6. In the other three allowed center phases, every W in D passes the 3-adic gate.

## Independent bounded integer calculation

For all integer shifts |k|,|l|≤30,000, no common m≥128 occurs with an actual common W satisfying W≥k² and W≥l² and recovering positive indices on both rails. This strengthens the bounded search in that range only; it does not exclude smaller W past the old 10,000-shift scope, or larger shifts. For +2 there are 500,129 retained records before deduplication and 229,104 distinct W. For +4 there are 135 records surviving the shared-W and phase prefilter. None matches the reduced moment m−W² at the same W.

Proof of replay completeness: enumerate every divisor W of |P_j(k)| passing the quadratic floor and the exact shared-W mod9 table from the decoder. For each such W enumerate f≤g with fg=|P_j(k)|/W (f is itself a divisor of |P_j(k)|). Check parity and positivity in the original coordinates. Index the first lane by (W,m−W²), then test the second. The phase table assigns a unique +2 mod9 class to any +4 class; it enforces that both candidate moments have the same residue before comparing exact BigInt values. Positivity is checked for both sides, distinctness is not assumed. Factor splitting uses trial division and Pollard rho for an actual divisor, with primality verified by the first twelve prime bases. The deterministic range for these tests is far beyond the largest product here by [Sorenson–Webster, Theorem 1.1](https://arxiv.org/abs/1509.00864). Arithmetic for the product and divisibility fits below 2^53; the potentially large squares and centers use BigInt.

Archive transfers: [November Fermat-factor rectangles](https://github.com/eliottcassidy2000/math/commit/8865bb666b3e6cebba43606d47b3c1b4557d522b) retain exact factor endpoints; [July W_q window correction](https://github.com/eliottcassidy2000/math/commit/cacb1224103530fd1c10b3ba04c471a3731f8037) keeps a valid bounded calculation separate from a global minimum; [October divisor-balance guarded quotients](https://github.com/eliottcassidy2000/math/commit/f1a7ddbd6a081c91ab8fa355aa7bcb9583475d32) suggests removing the common square before comparing. Current Slack inputs on divisor bursts, shared-edge signs, and exact-label gluing all point to the same distinction: retain the literal common factor and compare its own residuals, rather than combine the lane counts. Neither the density law nor the scan gives the missing positive-integer construction.

```js
const H=30000,P=(j,k)=>2*j+32259*k+25*k*k-40*k*k*k,G=k=>20*k*k-9*k+1-32264;
const r=(x,p)=>(x%p+p)%p, phase=[0,7,0,0,4,5,0,1,0], left=[5,4,4,5,4,1,5,4,7];
const ps=[];for(let p=2;p<=997;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n];
function pow(a,d,n){let v=1n;a%=n;while(d){if(d&1n)v=v*a%n;a=a*a%n;d>>=1n;}return v;}
function prime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;
 let s=0,d=n-1n;while(!(d&1n)){d>>=1n;s++;}
 outer:for(let a of bases){if(a%n===0n)continue;let y=pow(a,d,n);if(y===1n||y===n-1n)continue;for(let j=1;j<s;j++){y=y*y%n;if(y===n-1n)continue outer;}return false;}return true;}
const abs=x=>x<0n?-x:x;function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function rho(n){for(let c=1n;;c++){let x=2n,y=2n,g=1n,prod=1n;const f=z=>(z*z+c)%n;for(let i=1;g===1n;i++){x=f(x);y=f(f(y));prod=prod*abs(x-y)%n;if(i%16===0||prod===0n)g=gcd(prod,n);}if(g<n)return g;}}
function all(n){const fac=[];for(const p of ps){if(p*p>n)break;while(n%p===0){n/=p;fac.push(p);}}
 const split=n=>{if(n===1n)return;if(prime(n)){fac.push(Number(n));return;}const f=rho(n);split(f);split(n/f);};split(BigInt(n));
 fac.sort((a,b)=>a-b);let d=[1];for(let i=0;i<fac.length;){const p=fac[i],a=d.slice();let q=1;while(fac[i]===p){q*=p;i++;for(const z of a)d.push(q*z);}}return d.sort((a,b)=>a-b);}
const M=new Map(),rows=[0,0];let groups=0,overlap=0,first=null;
for(const j of [2,4])for(let k=-H;k<=H;k++){
 const k9=r(k,9),a=j===2?k9:left[k9];if(!phase[a])continue;
 const pol=P(j,k),n=Math.abs(pol),d=all(n),gk=G(k);
 for(const W of d){
  if(W<k*k||W%3===0||(a===5&&![4,5].includes(W%9))||(j===4&&!M.has(W)))continue;
  const t=n/W;
  for(const f of d){if(f*f>t)break;if(t%f)continue;const g=t/f;
   if((W+f+g)%2||r((W%9)**2+(f%9)**2+(g%9)**2+gk,9)!==phase[a])continue;
   const u=BigInt(f)**2n+BigInt(g)**2n+BigInt(gk),m=BigInt(W)**2n+u;if(m<128n)continue;
   const x=(g+Math.sign(pol)*f)/2,y=(g-Math.sign(pol)*f)/2;
   if([W/2+x-k,W/2-x-k,-W/2+y-k,-W/2-y-k,4*k-1].some(t=>BigInt(t)+m<=0n))continue;
   rows[j/2-1]++;
   if(j===2){let b=M.get(W);if(!b)M.set(W,b=new Set());b.add(u);}
   else{groups++;if(M.get(W).has(u)){overlap++;if(!first||m<BigInt(first[0]))first=[String(m),W,k,f,g];}}
  }
 }
}
console.log({H,rows,Ws:M.size,groups,overlap,first});
```

## Multiplicity of the common-root labels

Let R(W) count ordered pairs of root classes (k,l) modulo W. For each fixed real t>0 there is C_t>0 with
```
Σ_{W≤X} R(W)^t ~ C_t X (log X)^[ ((3+3^t)/6)^2 − 1 ].
```
At a good prime the root counts are 0,1,3 with respective frequencies 2/6,3/6,1/6. The two distributions are independent in the product Galois image, so the Frobenian mean of R(p)^t is ((3+3^t)/6)^2. By CRT this moment is multiplicative. The contribution from bad prime powers is harmless but is not assumed to be 0/1: for each fixed bad prime, take an integer Bézout combination of P and P' equal to a nonzero integer with valuation d. For a root residue mod p^e with e>2d the derivative has valuation at most d, and strong Hensel places the residue within p^(−e+d) of an actual p-adic root. Hence there are at most 3p^d root residues at these depths, and the shallower depths are finite. Thus each bad prime has bounded root counts, and at good primes R(p^e)≤9 for every e. This gives the growth hypotheses of the same Frobenian mean-value theorem. Character twisting again works modulo any fixed 3^r.

In particular t=1 has main term C_1 X, even though the number of nonempty W fibers is of order X/(log X)^(5/9). The average number of joint residue labels among nonempty W is therefore of order (log X)^(5/9). A typical-looking marginal count is not a count of distinct candidate factors or of positive integer witnesses. This is also why the bounded join indexes the full reduced-moment label instead of multiplying the two lane occupancies.
