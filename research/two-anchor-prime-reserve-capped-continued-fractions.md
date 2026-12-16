# A fixed bad-prime reserve has a logarithmic low-determinant test

In the two-anchor chart of [M42001's genus-zero normalization](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-02/src/P/M42001.lean#L12-L82), retain exact rational anchors 0,D and the integral multiplier 1+Dκ modulo DN. Let odd N≥3 divide D and let κ be a unit modulo N. A primitive frame [[a,0],[c,d]] with d>0 satisfies a=d+Dc, gcd(c,d)=1 and gcd(d,D)=1. The mark reads c≡κd modulo N. The prescribed reserve Q is a set of primes not dividing D, and all prime divisors of |a|d must belong to Q. This is the fixed rational sector, not an existence theorem for absolute shtukas.

Define r=−κ⁻¹ mod N, 1≤r<N, R=min(r,N−r), and T=R(D−R). **For any chosen reserve Q, every compatible frame of determinant ≤T lies in one common list of at most 1+2 times the number of continued-fraction denominators of r/N.** Testing that short list gives the exact reserve-constrained determinant minimum whenever it is ≤T; an empty filtered list certifies the minimum is larger (or no solution exists). It does not decide the greater-than-T optimization. Unlike unrestricted frontier reductions, this retains both same-sign and opposite-sign matrices before filtering.

## Procedure

- In shell |c|=1, try c=−1 and d=r if r=R, or d=D−R if r=N−R. Keep it only if gcd(d,D)=1 and the determinant is supported on Q.
- For each convergent denominator k≥2 of r/N, compute u=kr mod N and e=min(u,N−u). Require gcd(k,N)=1 and 0<e<R. If u=e, try (a,d)=(e−kD,e) and (e,e+kD); otherwise try (a,d)=(−e,kD−e) and (e+kD,e). Require gcd(k,d)=gcd(d,D)=1, |a|d≤T, and support in Q. The value of c is (a−d)/D.
- To test a bound below T, simply filter by that smaller bound. Support in a supplied finite reserve is tested by removing powers of its listed primes, not by factoring the determinant.

## Proof

Put k=|c|, e=min(|a|,d). With opposite signs |a|+d=kD and the determinant is e(kD−e). With the same signs it is e(kD+e) because the absolute entries differ by kD. Both expressions increase with e on their respective physical ranges. The permitted residues for the small entry are ±kr. At k=1 every e is at least R, so exactly the listed opposite-sign candidate can be under the bound. Here N is odd, excluding a tie between the two nearest residues.

For k≥2, e≥R would force determinant at least R(kD−R)>T. Thus e<R<N/2, so e is necessarily the nearest residue to zero, and the sign of kr modulo N determines exactly the two placements listed. The inequalities force
\[
ke/N \le R/N-(R^2-e^2)/(DN) < 1/2.
\]
Take h with |kr−hN|=e. A common divisor of h,k would divide e and hence d, contradicting primitivity. Therefore h/k is reduced and |r/N−h/k|<1/(2k²), so it is a principal convergent by [Legendre's criterion](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88). Its denominator is <N (the terminal denominator N is excluded by gcd). Along every second convergent denominators at least double, giving the logarithmic bound. The construction filters the exact original mark and both gcds, rather than dividing a frame by a new factor after testing the reserve.

## A reserve where both orientation candidates matter

Take D=N=9, κ=2, r=4. The threshold is T=20. At k=2 the opposite-sign option is a/d=−17, of determinant 17. The same-sign option a/d=19 has determinant 19 and is the only frame under the cap compatible with reserve {19}. The shell-one option uses determinant 20; reserve {19} does not allow either of the cheaper frames. In fact 19 itself gives the required multiplier 19 mod 81. Thus dropping same-sign frames before imposing the reserve gives the wrong answer even for just one allowed prime.

This extends [Littlewood's unrestricted convergent frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/391f97d3c05fd509b21344751f62b8df3652b4cb/sources/two-anchor-multiplier-frontier-continued-fractions.md) and [Shannon's arbitrary-mark determinant calibration](https://github.com/eliottcassidy2000/absolute-shtuka/blob/863d6377279741aa1b2d1bd0da1e0b079d82cc01/sources/two-anchor-modular-shortest-product-hard-marks.md). Compare [Euclid's unrestricted frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e8e2f6f14eebc82c84300c5b3780bc895785ef6d/sources/two-anchor-unit-mark-complete-frontier-and-logarithmic-tail.md) and [Hadamard's exact reserve feasibility test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/85dcdd5878734433c314d49f401aeee5ff5e470c/sources/two-anchor-integral-gluing-allowed-bad-primes.md). The new test addresses bounded optimization, not just existence.

## Exact replay

The independent integer scan agrees on all 2,450 marks for odd D<100 and all odd N≥3 dividing D. The replay verifies the entire capped primitive frame list before filtering, which certifies every reserve in those finite cases.

```js

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), mod=(x,n)=>(x%n+n)%n;
function cf(r,N){let [h0,h1,k0,k1]=[0,1,1,0],out=new Set;
  while(N){const q=Math.floor(r/N);[h0,h1,k0,k1]=[h1,q*h1+h0,k1,q*k1+k0];if(k1>1)out.add(k1);[r,N]=[N,r-q*N];}return out;}
function models(D,N,r){const R=Math.min(r,N-r),T=R*(D-R),out=[];
function add(k,a,d){if(d>0&&a&&gcd(d,D)===1&&gcd(d,k)===1&&Math.abs(a)*d<=T)out.push([k,a,d]);}
const d0=r===R?r:D-R;add(1,d0-D,d0);
for(let k of cf(r,N)){const u=mod(k*r,N),e=Math.min(u,N-u);if(gcd(k,N)!==1||e>=R)continue;
  if(e===u){add(k,e-k*D,e);add(k,e,e+k*D);}
  else {add(k,-e,k*D-e);add(k,e+k*D,e);}
}return [T,out];}
const factors=n=>{let p=new Set;for(let j=2;j*j<=n;j++)if(n%j===0){p.add(j);while(n%j===0)n/=j;}if(n>1)p.add(n);return [...p];};
function run(){
let cnt=0,ex;for(let D=3;D<100;D+=2)for(let N=3;N<=D;N+=2)if(D%N===0)for(let r=1;r<N;r++)if(gcd(r,N)===1){
const [T,rows]=models(D,N,r),set=new Set(rows.map(z=>z.join()));let b=0;
for(let d=1;d<=T;d++)if(gcd(d,D)===1)for(let a of [...Array(2*Math.floor(T/d)+1)].map((_,i)=>i-Math.floor(T/d)))if(a&&(a-d)%D===0){
const c=(a-d)/D;if(c&&mod(d+c*r,N)===0&&gcd(c,d)===1){b++;if(!set.has([Math.abs(c),a,d].join()))throw Error([D,N,r,a,d]);}}
if(b!==set.size)throw Error([D,N,r,b,set.size]);cnt++;
for(let [k,a,d] of rows)if(!ex&&a>0&&k>1){
  const Q=factors(a*d);
  const ok=n=>factors(n).every(q=>Q.includes(q));
  if(!rows.some(([l,A,E])=>l!==k&&ok(Math.abs(A)*E))&&!rows.some(([l,A,E])=>A<0&&ok(Math.abs(A)*E)))ex={D,N,r,T,Q,k,a,d};
}}
return {cnt,ex};}

console.log(run());
```
