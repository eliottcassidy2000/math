# One-pause conic border: exact coverage up through 2d+19, with small exceptions

2026-12-22. Extension of [Shannon's conic Fourier intermediate-prime veto](https://github.com/eliottcassidy2000/math/blob/1e0f37ba3dce9867589c121fd311315221db1201/research/shannon-gilbreath-long-run-conic-fourier-intermediate-prime-veto.md), which proves every prime d<p<=2d+3 unsafe for the odd-M one-pause rail. The new exact result is that for every even d>=10 (M=d−1), every prime d<p<=2d+19 is unsafe. For d=4,6,8 and the added offsets p−2d=5,7,...,19 the exact safe exceptions are
```
d=4 : p=13,17,19,23
d=6 : p=19,23,29,31
d=8 : p=29.
```
This is a result in the periodic-control model, not Gilbreath's conjecture on actual primes.

## 1. Bounded defect moment polynomial

Use Shannon's center conic K=j²+d²M r², j in [-d/2,d/2], p>d. Put d even and p=2d+c with c odd and 5<=c<=19. The coefficient d² is a square, so absorb it into r. If K is omitted then K≠0 (j=r=0 covers zero), and, because 0 lies in the interval, the Legendre symbols obey χ(K/M)=-1. Write σ=χ(M) and δ=χ(-1). The full conic projection R={x: χ((K−x²)/M)≥0} is symmetric, excludes 0 and is contained in J=F_p\[-d/2,d/2]. Shannon's complete conic count gives
```
|R|=(p+1−σ(δ+1))/2.
|J\R|=2n, n=(c−3+σ(δ+1))/4.
```
For these offsets n is at most four. Write the defect as ±x_1,...,±x_n and z_i=x_i².

For each positive j with 2j<p−1, expansion by Euler's criterion and sum over x∈F_p gives
```
R_j = Σ_(x∈R) x^(2j)
    = [(1−σ)/2 − σδ·binom(2j,j)/(2·4^j)] K^j.
```
Indeed the unweighted power sum vanishes; the character sum has only the x^(p−1) term, with coefficient δ·binom(2j,j)/4^j·K^j; the roots x²=K contribute (1−σ)K^j. The field sum of x^(p−1) is −1. The complement moments J_j=−2Σ_(x=1)^(d/2)x^(2j) are given by the finite-sum polynomial at d/2≡−c/4 mod p. Its rational coefficients are invertible for p>2j+1, which holds for the required j≤n+2 at every candidate p≥c+8.

Hence the exact defect power sums are m_j=(J_j−R_j)/2 and Newton's recursive elementary symmetric polynomials
```
E_0=1, E_l=(Σ_(j=1)^l (-1)^(j−1) E_(l−j) m_j)/l
```
must satisfy E_(n+1)(K)=E_(n+2)(K)=0 because there are only n distinct paired defect points. This is a finite algebraic closure test at each fixed additive border c. Its resultant gives an integer prime-support obstruction independent of d and without enumerating the actual h-long interval. If a resultant numerator is nonzero, only primes dividing it can survive. It is a necessary screen, not a sufficient one.

## 2. Resultant and Fourier certificate

All 16 resultants for c=5,7,...,19 and σ=±1 are nonzero. For example c=5,σ=+1 gives −3304873/2^54, numerator 11³·13·191; only p=13 meets the parity and d≥4 requirements. For c=7,σ=+1 the numerator 174271097 factors as 7³·11²·13·17·19; only p19 meets them (p11 has d2). The other signs and offsets are evaluated exactly by the replay.

For p>=4096 there cannot be an omission for these border offsets: the run interval length L=d+1=(p−c)/2+1 satisfies
```
L(1−1/p) > p/2−10 > 2√p(1+log p) >= 2√p H_((p−1)/2)
```
by Shannon's Fourier conic bound. The middle inequality holds at p4096 and the derivative of the positive difference is 1/2−(3+log p)/√p>0 thereafter. The degenerate K=0 already has the actual vertex. Thus we need consider only p<4096. Filter primes p=c+8 mod4, p>=c+8, by each nonzero resultant numerator AND the actual character σ=χ(M). This leaves precisely 11 candidates:
```
(c,σ,p,d,#omissions)
(5,+,13,4,1), (7,+,19,6,1), (9,−,17,4,1),
(9,−,397,194,0), (11,−,19,4,1), (11,−,23,6,1),
(13,+,29,8,1), (15,+,23,4,3), (17,+,29,6,2),
(17,−,41,12,0), (19,+,31,6,1).
```
Direct exact square-conic checks of these eleven give the nine exceptions above. Neither the moment nor Fourier input is applied to an actual prime-gap adjacency assertion.

## 3. Executable exact replay

The following rational arithmetic produces all resultants, then computes the eleven real candidates and checks their exact conic omissions. No factorization of large resultant numerators is required; the Fourier bound truncates the prime scan.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
let Z=Q(0),O=Q(1);
function add(a,b){return Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}function neg(a){return [-a[0],a[1]]}function sub(a,b){return add(a,neg(b))}function mul(a,b){return Q(a[0]*b[0],a[1]*b[1])}function div(a,b){return Q(a[0]*b[1],a[1]*b[0])}
function trim(a){while(a.length&&a.at(-1)[0]===0n)a.pop();return a}
function pa(a,b){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]??Z,b[i]??Z)))}function pn(a){return a.map(neg)}function ps(a,b){return pa(a,pn(b))}function pm(a,b){let c=Array(a.length+b.length-1).fill(Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return trim(c)}function sc(a,c){return trim(a.map(x=>mul(x,c)))}
function pp(a,n){let z=[O];for(let j=0;j<n;j++)z=pm(z,a);return z}
function det(M){let n=M.length,A=M.map(row=>row.slice()),z=O;for(let i=0;i<n;i++){let j=i;while(j<n&&A[j][i][0]===0n)j++;if(j===n)return Z;if(j!==i){[A[i],A[j]]=[A[j],A[i]];z=neg(z)}let p=A[i][i];z=mul(z,p);for(let k=i+1;k<n;k++){let q=div(A[k][i],p);for(let l=i;l<n;l++)A[k][l]=sub(A[k][l],mul(q,A[i][l]))}}return z}
function resultant(a,b){let m=a.length-1,n=b.length-1,N=m+n,M=[];for(let i=0;i<n;i++)M.push(Array.from({length:N},(_,j)=>a[m-(j-i)]??Z));for(let i=0;i<m;i++)M.push(Array.from({length:N},(_,j)=>b[n-(j-i)]??Z));return det(M)}
function J(c,j){let h=Q(-c,4),h2=mul(h,h),h3=mul(h2,h),h4=mul(h2,h2),f=mul(mul(h,add(h,O)),add(mul(Q(2),h),O));let s=j===1?div(f,Q(6)):j===2?div(mul(f,sub(add(mul(Q(3),h2),mul(Q(3),h)),O)),Q(30)):div(mul(f,add(sub(add(mul(Q(3),h4),mul(Q(6),h3)),mul(Q(3),h)),O)),Q(42));return mul(Q(-2),s)}
function mom(c,sgn,j){let delta=c%4===1?1:-1;let bin=[0,2,6,20][j];let v=sub(Q(1-sgn,2),Q(sgn*delta*bin,2*4**j));let p=Array(j+1).fill(Z);p[0]=div(J(c,j),Q(2));p[j]=div(neg(v),Q(2));return trim(p)}
function fmt(a){return a.map(x=>x[0]+"/"+x[1])}
function binom(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x}
function Bnums(N){let b=[O];for(let n=1;n<=N;n++){let z=Z;for(let j=0;j<n;j++)z=add(z,mul(Q(binom(n+1,j)),b[j]));b.push(div(neg(z),Q(n+1)))}return b}
function powq(x,j){let z=O;for(let k=0;k<j;k++)z=mul(z,x);return z}
function Jg(c,j){let h=Q(-c,4),n=2*j+1,B=Bnums(n),v=Z;for(let k=0;k<n;k++)v=add(v,mul(mul(Q(binom(n,k)),B[k]),powq(add(h,O),n-k)));return mul(Q(-2,n),v)}
function mg(c,sg,j){let del=c%4===1?1:-1,v=sub(Q(1-sg,2),Q(BigInt(sg*del)*binom(2*j,j),2n*4n**BigInt(j)));let p=Array(j+1).fill(Z);p[0]=div(Jg(c,j),Q(2));p[j]=div(neg(v),Q(2));return trim(p)}
function ff(x){x=x<0n?-x:x;let a=[];for(let p=3n;p*p<=x&&p<=1000000n;p+=2n)if(x%p===0n){let e=0;while(x%p===0n){x/=p;e++}a.push([p.toString(),e])}if(x>1n)a.push([x.toString(),1]);return a}

function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1}
function mod(x,p){return(x%p+p)%p}
let possible=[],safe=[],count=0;
for(let c=5;c<=19;c+=2)for(let s of [1,-1]){
 let n=(c-3+s*(c%4===1?2:0))/4,E=[[O]];
 for(let j=1;j<=n+2;j++){let z=[];for(let i=1;i<=j;i++)z=pa(z,sc(pm(E[j-i],mg(c,s,i)),Q(i%2?1:-1)));E.push(sc(z,Q(1,j)))}
 let res=resultant(E[n+1],E[n+2]);if(res[0]===0n)throw Error("zero resultant");count++;
 for(let p=c+8;p<4096;p+=4){if(!prime(p))continue;if(res[1]%BigInt(p)===0n)throw Error("bad denominator");if(res[0]%BigInt(p)!==0n)continue;
 let d=(p-c)/2,M=d-1,h=d/2,sq=new Uint8Array(p);for(let r=0;r<p;r++)sq[r*r%p]=1;if((sq[M]?1:-1)!==s)continue;
 let omitted=[];for(let K=0;K<p;K++){let good=false;for(let j=0;j<=h;j++)if(sq[mod(K-j*j,p)*M%p]){good=true;break}if(!good)omitted.push(K)}
 possible.push([c,s,p,d,omitted.length]);if(omitted.length)safe.push([d,p,omitted])
 }
}
if(count!==16||possible.length!==11||safe.length!==9)throw Error("census");
console.log(possible,safe)
```

## 4. Three archive routes

- [December 998001 complement lift](https://github.com/eliottcassidy2000/math/blob/06decbb056fc2cff265ba0a9caa1ac9efd5671c1/05-knowledge/results/decimal_998001_complement_lift_and_digit_cubes_20261209.md), §2: every lift reports a complete alphabet except one exact reflected block. Here the omitted conic projection is also a small marked complement, and Newton's identities retain its entire polynomial rather than just its cardinality. The two complement laws have different carriers.
- [Frieze gauge precision descent](https://github.com/eliottcassidy2000/math/blob/0580939a01f2208fd82d89d654c02a2c356bb839/research/frieze-gauge-precision-descent-finite-fibers-shrink.md): all layers have constant-size fibers despite a drastically shrinking actual transition image; similarly the conic moment polynomial and its actual roots are more restrictive than the cardinality of the complement. This is a comparison of proof mechanisms, not a frieze realization of prime gaps.
- [March seven-tournament signed overlap census](https://github.com/eliottcassidy2000/math/blob/e8dd935ddbefa81a18370a50444389f5292aacae/05-knowledge/results/vitali_overlap_hidden_dim.out): H109 and H111 have the same unsigned overlap counts and second energy but the signed per-weight counts differ by +2 and −2. Our actual weighted even moments of the defect likewise distinguish configurations invisible to cardinality; the polynomial recurrence fixes the additional read rather than treating moments independently.

The method gives an explicit fixed-offset obstruction scheme for larger c. For asymptotics beyond bounded c, the moment degree grows with the border defect; the Fourier bound in Shannon's theorem is still the essential uniform tool.
