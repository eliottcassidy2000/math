# A constant-Haar maximal square anchor, and its sharp Büchi isolation fence

**Scope.** Unconditional extension of [Euclid's primitive square-anchor finite/Haar separation](https://github.com/eliottcassidy2000/math/commit/9fc4c922b1d3c8a790911badfe9617f8946defd7). Full, untruncated finite moments cannot transfer uniformly from Haar at the physical square scale. The following is not a pointwise Erdős #367 bound.

Fix n>=3 and t>=1. Take a_i=(t+i)^2-t^2=i(2t+i) for i=0,...,n-1, span X=(n-1)(2t+n-1), and Y=t^2. The gcd is exactly one, since gcd(2t+1,4t+4)=1. Write B_2(k) for the product of the full p-primary parts of k at exponents >=2. The finite mean
```
F_n(Y;a) = (1/Y) sum_{1<=x<=Y} product_i sqrt(B_2(x+a_i))
```
has at its upper endpoint a summand giving
```
F_n(Y;a) >= product_{i=0}^{n-1}(t+i)/t^2
           ~ t^(n-2) ~ [X/(2(n-1))]^(n-2).
```
This attains the asymptotically largest possible single-row contribution, since all x+a_i<=Y+X. At n=5 it is X^3/512 asymptotically, with Y~X²/64.

## 1. A positive-density family with literally the same normalized Haar factor

For each prime p<=2n, fix t congruent to 1 mod p^(K_p+1), where K_p=max v_p(a_j(1)-a_i(1)) over i<j. Let C be the product of these finitely many prime powers. The entire distance tree at those primes is constant, since every pair valuation is constant and the rooted partition data determine the local integral. At p>2n impose
```
p² does not divide 2t+s, for every s=1,...,2n-3.
```
All difference labels are (j-i)(2t+i+j). Consequently if p>2n no squared prime divides a difference. For w_p(v)=1 at v<=1, p^(v/2) otherwise, M_p=E w_p(v_p(x)), J_p=E product_i w_p(v_p(x-a_i)), we then have J_p=1+n(M_p-1), since all n events of valuation>=2 are disjoint. The normalized factor J_p/M_p^n is independent of t. The full normalized product A_n is therefore ONE fixed positive constant on the whole family. The infinite product converges, as M_p=1+p^-1+p^-3/2-p^-2 and the large-p normalized factors are 1+O_n(p^-2).

The family has natural density
```
C^-1 product_{p>2n} (1-(2n-3)/p²)>0.
```
For truncations this is exact by CRT. For t<=T, any forbidden large p must satisfy p<=sqrt(2T+2n-3), and the count discarded at p>z is at most (2n-3)sum_{z<p<=sqrt(2T+2n-3)} (T/p²+1)=O_n(T/z+sqrt(T)). Divide by T and send z to infinity. In particular this gives examples with X comparable to any sufficiently large proposed height, and the same constant Haar value.

For n=5 an optimized explicit small bank is t=1 mod 864 (32*27); impose the seven exclusions at all p>=5. At p=2 maximum depth 4 and at p=3 maximum depth 2 are frozen. Direct exact local integrals are
```
J_2 = 17/2 + 4 sqrt(2)
J_3 = 23/9 + sqrt(3).
```
The constant is (J_2/M_2^5)(J_3/M_3^5) product_{p>=5}(1+5(M_p-1))/M_p^5, at density (1/864)product_{p>=5}(1-7/p²). In the first 10^6 starts the congruence has 1,158 representatives and 585 pass its entire true square sieve. First starts 1,1729,2593,3457,6913,7777,8641,10369; last 997921. Both exact small-prime integrals were independently checked at every surviving start.

## 2. The rare square spike is sharply isolated at a 4/3 scale

Suppose a second x>=0 produces squares at the first three sites, with roots u_0<u_1<u_2. Write a=u_1-u_0, b=u_2-u_1 and D=2t+1. The two positive consecutive square differences are D,D+2, so a,b odd and
```
D=a(2u_1-a),  2u_1(b-a)+a²+b²=2.
```
If b>=a, all terms in the latter equality are nonnegative and force a=b=1; then x=t². Otherwise a-b>=2, and
```
u_1=(a²+b²-2)/(2(a-b)) <= a²/2,
D <= a³, a>=D^(1/3),
u_0=(D/a-a)/2 <= D^(2/3)/2.
```
Thus EVERY nontrivial three-square anchor is at x <= D^(4/3)/4. The exponent and leading constant are asymptotically sharp already for three sites: choose odd a>=5, b=a-2, u_1=(a-1)²/2, u_0=u_1-a and u_2=u_1+b. Then D=a³-3a²+a, t=(D-1)/2, and x=u_0² ~ D^(4/3)/4. For all larger n the fence holds, but this extremal example is not claimed to extend all n.

There are at most tau(D) distinct possible x (positive factorizations of D into a and D/a). For fixed n and t large, every nontrivial all-square row contributes O_n(t^(2n/3)) before division by Y=t². Hence the total contribution of all nontrivial all-square rows is at most t^(2n/3-2+o(1)), versus the trivial row's t^(n-2). It is a relative O(t^(-n/3+o(1))) correction. This is an actual physical anchor count, not an approximation to the nonsquare powerful tail.

## 3. Relation to a fresh Büchi result and arithmetic tensor geometry

[Smith, A Uniform Square Test for Integral Translates, Dec 2026](https://github.com/evnsnclr/solved-conjectures/blob/c64ab884c18767ae70b10332d161be6fb77833ed/results/buchi/PROOF.md) reports an existential uniform length M, using the [OpenAI Vojta/linear-forms work](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf). The relevant mechanism is a common exceptional homogeneous polynomial for all 27-value blocks: interpolate three named losses to force at most two large losses per place, truncate radicals, then translate through more positions than the fixed polynomial degree. For offsets a_i above the all-square row at x is exactly the square-values condition for (T+t)^2+(x-t²). As stated, Smith's theorem would remove every nontrivial all-square row at sufficiently large fixed n. Our explicit three-site height fence does not use Smith's theorem, yields the sharp 4/3 power without any deep input, and makes no claim that n=5 suffices for global uniqueness. The common polynomial mechanism is particularly relevant for testing which physical anchor classes can ever support an untruncated moment transfer.

Three unrelated archive routes:
- [Lagrange's synchronized squarefree Fermat-shift sieve](https://github.com/eliottcassidy2000/math/commit/d19f16a356e0465f8af0cc5a382253d4543835c5) keeps all squared-prime phases on a common shift, but is Haar-random rather than integer. The present affine forms permit the elementary tail bound, so the resulting density is on actual integers.
- [Widened Collatz spare-read square aperture](https://github.com/eliottcassidy2000/math/commit/5877d2cfae1aa9faf593e51af0b8d52a012f48ae) separates the cost of a feasible square lift from the formal bit budget. Here one physical square row retains maximal contribution while all local moments are fixed.
- [Five-anchor elliptic square-field collision](https://github.com/eliottcassidy2000/math/commit/998153879efd363fa24df87ec37de1f699fd013c) factors a difference of squares and uses a physical height cutoff to enforce the only collision. Our factorization and second-difference equation likewise give actual height isolation but concern integer translates instead of trace decoding.

## Replay

The first code checks the sharp three-site fence on all factorizations of D for t=1,...,30,000 (30,349 square triples, 349 nontrivial), and 499 sharp-family fixtures. The second checks the literal 585-start sieve and exact local moments.
```js
let count=0,non=0,maxRatio=0;const sq=x=>{let r=Math.floor(Math.sqrt(x));return r*r===x};for(let t=1;t<=30000;t++){let D=2*t+1;for(let a=1;a*a<=D;a+=2)if(D%a===0){let u=(D/a-a)/2,x=u*u;if(!sq(x+4*t+4))continue;count++;if(x!==t*t){non++;if(64n*BigInt(x)**3n>BigInt(D)**4n)throw Error('bad');maxRatio=Math.max(maxRatio,x/(D**(4/3)/4));}}}let extremal=0;for(let a=5;a<=1001;a+=2){let b=a-2,u1=(a-1)**2/2,u0=u1-a,u2=u1+b,D=a*(2*u1-a),t=(D-1)/2;if(BigInt(u2)**2n-2n*BigInt(u1)**2n+BigInt(u0)**2n!==2n||D!==2*t+1)throw Error('family');extremal++}text({count,non,maxRatio,extremal})
```
```js
function gp(p,j){return j%2?[0n,p**BigInt((j-1)/2)]:[p**BigInt(j/2),0n]}
function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function scale(a,n){return a.map(x=>x*n)}function pow(a,k,p){let q=[1n,0n];while(k--)q=mul(q,a,p);return q}
function cmp(a,b,p){let x=a[0]-b[0],y=a[1]-b[1];if(!x)return y<0n?-1:y>0n?1:0;if(!y||x>0n&&y>0n||x<0n&&y<0n)return x>0n?1:-1;let z=x*x-p*y*y;return x>0n?(z>0n?1:-1):(z>0n?-1:1)}
function v(x,p){x=x<0n?-x:x;if(!x)throw Error("distinct");let i=0;while(x%p===0n){x/=p;i++}return i}
function moment(A,p,K){let den=p**BigInt(K+2),out=[0n,0n];function weight(d){return d>=2?gp(p,d):[1n,0n]}
function dfs(S,d,outer){if(d===K+1){if(S.length!==1)throw Error("leaf");let tail=d===1?[2n*p-1n,1n]:scale(add(gp(p,d),gp(p,d-1)),p);out=add(out,mul(outer,tail,p));return}
let base=p**BigInt(d),groups=new Map();for(let a of S){let t=String(a/base%p);if(!groups.has(t))groups.set(t,[]);groups.get(t).push(a)}
let W=weight(d);if(BigInt(groups.size)<p)out=add(out,scale(mul(outer,pow(W,S.length,p),p),(p-BigInt(groups.size))*p**BigInt(K+1-d)));for(let T of groups.values())dfs(T,d+1,mul(outer,pow(W,S.length-T.length,p),p))}
dfs(A,0,[1n,0n]);return{out,den}}
function prof(A,p){let n=A.length,K=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)K=Math.max(K,v(A[i]-A[j],p));let m=Array(n+1).fill(0),best=0;
for(let x of A){let scores=[];for(let j=1;j<=K;j++){let mod=p**BigInt(j),s=A.filter(y=>(y-x)%mod===0n).length;scores[j]=s;for(let k=3;k<=s;k++)m[k]=Math.max(m[k],j)}
let r=0;if(K>=2){r=2*scores[2]-4;best=Math.max(best,r);for(let j=3;j<=K;j++){r+=scores[j]-2;best=Math.max(best,r)}}}let marginal=m.slice(3).reduce((a,b)=>a+(b>=2?b:0),0);let anchored=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){let d=Math.min(v(A[i]-A[j],p),v(A[i]-A[k],p)),h=Array(n+1).fill(0);for(let r=2;r<=d;r++){let mod=p**BigInt(r),size=A.filter(y=>(y-A[i])%mod===0n).length;for(let m=3;m<=size;m++)h[m]=r}anchored=Math.max(anchored,h.reduce((a,b)=>a+b,0))}if(anchored!==best)throw Error('anchor');return{K,E2:best,marginal,anchored,m}}

let N=1000000,ps=[];for(let p=5;p*p<=2*N+7;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0))ps.push(p)}
let accepted=0,seen=0,first=[],last=0;for(let t=1;t<=N;t+=864){seen++;if(ps.every(p=>{let u=(2*t+1)%(p*p);return u!==0&&u+6<p*p})){accepted++;if(first.length<8)first.push(t);last=t;let A=Array.from({length:5},(_,i)=>BigInt(i*(2*t+i)));for(let p of [2n,3n]){let z=moment(A,p,prof(A,p).K),a=Array.from({length:5},(_,i)=>BigInt(i*(2+i))),w=moment(a,p,prof(a,p).K);if(cmp(scale(z.out,w.den),scale(w.out,z.den),p))throw Error('bad')}}}text({seen,accepted,first,last})
```
