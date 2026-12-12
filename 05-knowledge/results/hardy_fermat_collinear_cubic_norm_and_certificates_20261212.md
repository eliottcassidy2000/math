# Collinear Fermat points: a cubic norm obstruction and certificates through 199

A partial result for the [generalized Fermat docket](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/main/generalised-flt.md). On X+Y=Z, the residual factor after removing the trivial and cyclotomic factors is irreducible over Q for every prime 11≤p≤199, of degree 6 floor((p−5)/6). For p=5,7 there is no residual factor. No priority for individual cases is claimed. This does not treat off-line points, arbitrary exponents, or the classification of number fields.

[Euler's quotient note](https://github.com/eliottcassidy2000/each-problem/commit/97487f944a43932450b6e03da13ffe777d3e6689) uses the same invariant with the opposite sign. [Karapetyan–Hambardzumyan, Theorem 1.7](https://arxiv.org/pdf/2510.00020) transfers quotient irreducibility to residual irreducibility for prime exponents (and notes prior work of Helou). Here is a separate arithmetic certificate that does not need the factor-invariance theorem: conditional only on the quotient having full degree, the relative cubic discriminant is **automatically nonsquare** for every prime exponent p≥11. A cubic residue test then verifies the sextet in the finite cases.

## Quotient and fibre

Put A=t²−t+1, B=t(t−1), u=B²/A³. The elementary symmetric functions of the triple (t,1−t,−1) are 0,−A,B. Its scaled power sums generate −log(1−Az²−Bz³), so at prime p
```
t^p+(1−t)^p−1 = p B A^(3m+r) Q_p(u),
m=floor((p−5)/6), r=1 for p≡5 mod 6, r=2 for p≡1 mod 6.
Q_p(u)=sum_{k=0}^m [(i+j−1)!/(i!j!)] u^k,
j=2k+1, i=(p−3j)/2.
```
The coefficient is a binomial coefficient divided by i+j. Its product with p is integral by the power-sum recurrence with formal A,B; since i+j<p, the ratio is itself integral. All coefficients are positive and the constant term is one. Thus the cyclotomic exponent is exactly r; the stripped factor A^(3m)Q_p(u) has degree 6m (its k=0 term has strictly highest degree).

For a quotient root u, put w=t(1−t). Then w^2=u(1−w)^3, with monic cubic and discriminant
```
f_u(w)=w³+(1/u−3)w²+3w−1,
disc(f_u)=(4−27u)/u³.
```
The other two roots are (t−1)/t² and −t/(1−t)², by invariance under t↦1/t and t↦1/(1−t). No quotient root is zero or 4/27 (both by positive coefficients). The three w-values are distinct, since the associated projective permutations only have a stabilizer at t∈{0,1,∞,−1,2,1/2} or A=0, all excluded. If the cubic is irreducible with nonsquare discriminant over K=Q(u), its S3 splitting field has degree six and lies in K(t). Conversely [K(t):K]≤6 from t²−t+w=0, so K(t) is exactly the cubic splitting field.

## Automatic nonsquare

Assume Q_p irreducible of degree m. In square classes the norm of the discriminant to Q equals
```
Norm((4−27u)/u) = (−27)^m Q_p(4/27)
                = (−1)^m (2^(p−1)−1)/(p 3^r).
```
The first equality uses Q_p(0)=1; the second is the power-sum identity at t=2 (A=3,B=2). For odd m the norm is negative. For even m, write h=(p−1)/2 and factor the numerator into coprime odd factors 2^h−1 and 2^h+1. Both are nonsquare: the first is 7 mod 8, and a square plus factor would force (a−1)(a+1)=2^h, possible for positive h only at h=3, whereas h≥5.

If r=2, ignore the square denominator 3²; one factor is unaffected by division by p and stays nonsquare. If r=1, h=3m+2 is even; only the minus factor is divisible by 3. If p also divides the minus factor, the plus factor stays nonsquare. Otherwise the minus factor divided by 3 is 5 mod 8, again nonsquare. In all cases the product after the indicated divisions cannot be square. A square over K has square norm; this rules it out.

## Independent finite certificates

In the table, q gives irreducible reduction of Q_p without degree loss. At the other prime l, u0 is a simple nonzero residue root of Q_p and 4−27u0≠0. Hensel embeds K into Q_l using that root. The monic cubic is integral there and its reduction has no root (check u0(1−w)^3−w²), so it is irreducible over K. The norm step supplies the rest and yields [Q(t):Q]=6m for all 42 prime exponents listed.

Do not look for irreducible reduction of the full residual at a good prime: its rational S3 action commutes with Frobenius, whereas the centralizer of a single 6m-cycle is cyclic. The cited paper, Corollary 4.7, proves the stronger every-prime result.

| p | m | q | l | u0 |
|---:|---:|---:|---:|---:|
| 11 | 1 | 2 | 2 | 1 |
| 13 | 1 | 3 | 3 | 1 |
| 17 | 2 | 2 | 5 | 3 |
| 19 | 2 | 2 | 7 | 4 |
| 23 | 3 | 3 | 2 | 1 |
| 29 | 4 | 7 | 3 | 1 |
| 31 | 4 | 3 | 11 | 5 |
| 37 | 5 | 23 | 11 | 8 |
| 41 | 6 | 2 | 11 | 9 |
| 43 | 6 | 5 | 11 | 9 |
| 47 | 7 | 3 | 13 | 1 |
| 53 | 8 | 23 | 2 | 1 |
| 59 | 9 | 2 | 19 | 11 |
| 61 | 9 | 17 | 3 | 1 |
| 67 | 10 | 67 | 2 | 1 |
| 71 | 11 | 3 | 13 | 3 |
| 73 | 11 | 23 | 5 | 4 |
| 79 | 12 | 61 | 2 | 1 |
| 83 | 13 | 29 | 7 | 6 |
| 89 | 14 | 7 | 5 | 4 |
| 97 | 15 | 11 | 31 | 9 |
| 101 | 16 | 3 | 19 | 18 |
| 103 | 16 | 3 | 11 | 8 |
| 107 | 17 | 17 | 2 | 1 |
| 109 | 17 | 23 | 53 | 38 |
| 113 | 18 | 97 | 3 | 1 |
| 127 | 20 | 47 | 19 | 3 |
| 131 | 21 | 5 | 29 | 9 |
| 137 | 22 | 277 | 2 | 1 |
| 139 | 22 | 29 | 3 | 1 |
| 149 | 24 | 137 | 2 | 1 |
| 151 | 24 | 17 | 2 | 1 |
| 157 | 25 | 11 | 31 | 7 |
| 163 | 26 | 107 | 2 | 1 |
| 167 | 27 | 61 | 29 | 6 |
| 173 | 28 | 43 | 11 | 9 |
| 179 | 29 | 89 | 2 | 1 |
| 181 | 29 | 79 | 29 | 9 |
| 191 | 31 | 37 | 2 | 1 |
| 193 | 31 | 547 | 11 | 9 |
| 197 | 32 | 367 | 5 | 4 |
| 199 | 32 | 103 | 17 | 5 |

JavaScript replay (no dependencies):
```js
const primes=N=>Array.from({length:N-1},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
const F=[1n];for(let j=1;j<=199;j++)F.push(BigInt(j)*F.at(-1));
function Q(p){const m=Math.floor((p-5)/6),a=[];for(let k=0;k<=m;k++){const j=2*k+1,i=(p-3*j)/2,d=F[i]*F[j],n=F[i+j-1];if(n%d)throw Error('nonintegral coefficient');a.push(n/d);}return a;}
function ring(q){
 const mod=x=>(x%q+q)%q;
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 const inv=x=>{let y=1;while(mod(x*y)!==1)y++;return y;};
 const rem=(a,b)=>{a=[...a];const c=inv(b.at(-1));while(a.length>=b.length){const t=mod(a.at(-1)*c),h=a.length-b.length;for(let j=0;j<b.length;j++)a[h+j]=mod(a[h+j]-t*b[j]);trim(a);}return a;};
 const mul=(a,b,f)=>{if(!a.length||!b.length)return[];const d=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)d[i+j]=mod(d[i+j]+a[i]*b[j]);return rem(trim(d),f);};
 const pow=(a,n,f)=>{let x=[1];while(n){if(n%2)x=mul(x,a,f);n=Math.floor(n/2);a=mul(a,a,f);}return x;};
 const gcd=(a,b)=>{while(b.length){const c=rem(a,b);a=b;b=c;}return a;};
 const eq=(a,b)=>a.join()===b.join();
 const irr=f=>{const n=f.length-1,x=rem([0,1],f);let t=x;for(let j=1;j<=n;j++){t=pow(t,q,f);if(j===n)return eq(t,x);if(n%j===0){const d=trim(Array.from({length:Math.max(x.length,t.length)},(_,k)=>mod((t[k]||0)-(x[k]||0))));if(gcd(f,d).length>1)return false;}}return false;};
 const at=(f,x)=>f.reduceRight((a,b)=>mod(a*x+b),0);
 return {mod,irr,at};
}
const out=[];
for(const p of primes(199).filter(p=>p>=11)){
 const a=Q(p);let quotient=null,cubic=null;
 for(const q of primes(2000)){
  if(a.at(-1)%BigInt(q)===0n)continue;
  const {mod,irr,at}=ring(q), f=a.map(c=>Number(c%BigInt(q)));
  if(quotient===null&&irr(f))quotient=q;
  if(cubic===null)for(let u=1;u<q;u++)if(at(f,u)===0&&at(f.slice(1).map((a,i)=>mod(a*(i+1))),u)!==0&&mod(4-27*u)!==0&&!Array.from({length:q},(_,w)=>mod(u*(1-w)**3-w*w)).includes(0)){cubic=[q,u];break;}
  if(quotient&&cubic)break;
 }
 out.push([p,a.length-1,quotient,cubic]);
}
if(out.length!==42||out.some(([p,m,q,c])=>!q||!c))throw Error('missing certificate');
console.log(out);

```
