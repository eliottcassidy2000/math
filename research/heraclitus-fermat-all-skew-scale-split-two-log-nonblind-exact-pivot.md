# Exact nonblind two-log determinant at every dyadic skew scale

2026-12-22, Heraclitus. Extends [Parmenides's double-blind jet law](https://github.com/eliottcassidy2000/math/blob/9ddbcc5718ef0a5bd034fa417d31d31b140fca50/research/fermat-split-two-log-double-blind-exact-root-law.md), Riemann's recent fixed-scale nonblind determinant, and [the two-scale Mersenne unit theorem](https://github.com/eliottcassidy2000/math/blob/8680388006c4a8d02a322e180a24f2a93146994e/research/fermat-two-parameter-odd-ideal-power-mersenne-unit.md). The [variable-modulus Jacobi veto](https://github.com/eliottcassidy2000/math/blob/cad51805be712a409b9ad6e02ee5d0bcee6aea92/research/nemenyi-fermat-variable-jacobi-mod8-and-all-scale-order-depth-obstruction.md) already excludes actual positive s for b≡7 mod8. This note instead quantifies a genuinely simultaneous two-log observation, at every skew scale, with application to rank-one gluing diagnostics rather than making an unnecessary alternative Fermat claim.

Let a=2^r, r≥3, b≡7 mod8, m=v₂(b+1)≥3 (b positive), delta=v₂(r). Write f(X)=X³+aX²+bX−a. The local claims below do not require a signature assumption. For the global unit claims assume f irreducible with signature (1,1), e.g. b>a²/3. It splits at 2 with one even root theta_0 and two odd roots theta_1≈+1, theta_2≈−1. Use the ordinary 2-adic logarithm on odd units (kills signs). Put vectors
    w_i=log(theta_i),
    l_i=log(1−theta_0/theta_i),
    c_i=r log(theta_0−theta_i) = r(w_i+l_i).
The multiplier r, not 3, is necessary at skew scales other than 8.

**Exact theorem:**
    v₂(det(w,c))=m+r+delta.
In particular for any nontrivial positive global unit with log vector h on the two odd embeddings, A=det(h,c), B=det(h,w) cannot both vanish. For an actual balanced positive dyadic solution t=a s with f(t)=2^(k+r) and k≥2, the B=0 case is impossible, and necessarily
    v₂(B)−rho=m+r+delta−D(k),
    rho=min_i v₂(h_i),
where
    X=v₂(k)+m−1, Y=r+delta,
    D(k)=min(X,Y) if X≠Y, and Y+1 if X=Y.
This is an exact classification of the required valuation of the remaining monitor, not just a uniform upper envelope. It prices the equality-threshold case (including even r) that the fixed-8 calculation did not isolate. In particular two actual surviving exponents k<k' both ≥2 would require
    v₂(k'−k) >= k−m+D(k) >= k−max(1,m−r−delta).
Thus the repulsion offset is uniformly bounded in terms of the actual coefficient depth and scale, not a computed fundamental unit. These necessary tests remain valid independently of the simpler exclusion by Jacobi.

## Root calculations
By Hensel the simple even root has v₂(theta_0)=r. Since f(−a)=−a(b+1) and its derivative is odd, v₂(theta_0+a)=r+m. At ±1 the polynomial values have valuation m, derivatives valuation1, so the two distinct odd roots are at exact distance valuation m−1 from the corresponding signs. Since m−1≥2, the log series gives
    v₂(w_i)=m−1.
The difference of their logs equals log(−theta_1/theta_2) and the root sum theta_1+theta_2=−a−theta_0 has valuation r+m, so
    v₂(w_1−w_2)=r+m.
Both l_i have valuation r. Their difference is the log of an odd unit differing from 1 by
    theta_0(theta_1−theta_2)/(theta_1(theta_2−theta_0)),
of exact valuation r+1 (the odd roots differ by valuation1). Thus
    v₂(l_i)=r,  v₂(l_1−l_2)=r+1.
The two terms in det(w,l)=(w_1−w_2) l_2 − w_2(l_1−l_2) have distinct valuations 2r+m and m+r, so v₂ det(w,c)=m+r+delta. This is the generalized nonblind determinant; using base-5 normalized logs would subtract four from its valuation.

## Unit monitor and the exact remaining valuation
For t=a s integral and f(t)=2^L, L=k+r, the odd root differences are units and the even root difference has v₂(t−theta_0)=L. The field is complex cubic by hypothesis. The element theta has ideal P^r, the element t−theta has ideal P^L at the named even-root prime. Hence eta=(t−theta)^r/theta^L is a positive algebraic unit. Its log vector is along h, because positive global units have rank one. On the odd root embeddings it equals c−Lw plus an error vector of valuation at least L+delta. Consequently
    v₂(A−LB) >= L+delta+rho.
The exact two-vector identity is
    (A−LB) w + B(Lw−c) = det(w,c) h.
At a coordinate attaining rho, the right side has valuation m+r+delta+rho. When L>r+1 the first summand on the left has valuation strictly greater, by v₂(w_i)=m−1. Hence B cannot vanish. In fact the minimum coordinate valuation of B(Lw−c) is exactly m+r+delta+rho, since the right side attains this minimum and the other summand is strictly deeper on both coordinates.

Now Lw−c=k w−r l. The two terms have valuations X and Y respectively. If X≠Y both coordinates have the smaller valuation. If X=Y, both cancel at order Y because their leading 2-adic digits are odd. Their coordinate difference has valuation Y+1 precisely: the two terms k(w_1−w_2), r(l_1−l_2) have valuations (Y−m+1)+(r+m)=Y+r+1 and Y+1, distinct. Thus the vector's minimum valuation is D(k)=Y+1. This gives the exact B valuation above, including this tied case.

The double-blind case is impossible even for arbitrary h≠0 (w,c are independent). For B=0, the simpler identity forces v₂(A)=rho+r+delta+1, so the unit monitor gives L≤r+1, i.e. k≤1; for the actual positive cubic at these b,a its value is already >2. Finally subtract the inequalities at k,k' and use the valuation of B at the first k to obtain repulsion. If m−1>r+delta the vector minimum is always r+delta, so v₂(B)=rho+m exactly. For the original r=3 and m=3, the three cases k odd, k=2 mod4, k=0 mod4 require v₂(B)−rho=4,2,3 respectively. At m=4, k odd gives 3, k even gives 4. This is additional relative to the fixed-scale nonblind theorem.

## Exact replay of the root-jet calculations
288 split root parameters r=3..10, m=3..14, b=2^m g−1 for g=1,3,5; for each checked all two-vector valuations for k=1..60 (17,280 comparisons). The local determinant does not require each replay field to have signature (1,1). No unit search is involved.
```js
const P=48n,M=1n<<P,mod=x=>(x%M+M)%M;
function v2(x){x=mod(x);if(!x)return Number(P);let n=0;while(!(x&1n)){x>>=1n;n++}return n}
function inv(a){a=mod(a);let x=1n;for(let i=0;i<7;i++)x=mod(x*(2n-a*x));return x}
function log(z){z=mod(z);if(z%4n===3n)z=mod(-z);let u=z-1n,p=1n,l=0n;
 for(let j=1n;j<=P;j++){p*=u;let v=0n,n=j;while(n%2n===0n){n>>=1n;v++}let q=mod((p>>v)*inv(n));l=mod(l+(j%2n?q:-q))}return l}
function roots(a,b){let R=[0n,1n],m=2n;for(let i=1n;i<P+1n;i++){let nm=m*2n;R=R.flatMap(x=>[x,x+m]).filter(x=>(x*x*x+a*x*x+b*x-a)%nm===0n);m=nm}return [R.find(x=>x%2n===0n),R.find(x=>x%4n===1n),R.find(x=>x%4n===3n)].map(mod)}
let cnt=0;
for(let r=3;r<=10;r++)for(let m=3;m<=14;m++)for(let g of [1n,3n,5n]){
 let a=1n<<BigInt(r),b=(1n<<BigInt(m))*g-1n,[e,u,v]=roots(a,b);
 let w=[log(u),log(v)],l=[log(1n-e*inv(u)),log(1n-e*inv(v))],c=[mod(BigInt(r)*log(e-u)),mod(BigInt(r)*log(e-v))],det=mod(w[0]*c[1]-w[1]*c[0]),delta=v2(BigInt(r));
 if(v2(e)!==r||v2(e+a)!==r+m||v2(w[0])!==m-1||v2(w[1])!==m-1||v2(w[0]-w[1])!==r+m||v2(l[0])!==r||v2(l[1])!==r||v2(l[0]-l[1])!==r+1||v2(det)!==m+r+delta)throw Error("jet");
 for(let k=1;k<=60;k++){let x=v2(BigInt(k))+m-1,y=delta+r,d=x===y?y+1:Math.min(x,y);
 if(Math.min(v2(BigInt(k+r)*w[0]-c[0]),v2(BigInt(k+r)*w[1]-c[1]))!==d)throw Error("norm")}
 cnt++}console.log(cnt,cnt*60)
```
The log series tail is zero mod2^48 for j>48 since its argument is in 1+4Z₂; roots are lifted to mod2^49 and then reduced. This is exact arithmetic, not a numerical-log heuristic.

## Three distinct archive mechanisms
* [Berggren tetrahedron local Smith split](https://github.com/eliottcassidy2000/math/blob/81f7f5adf310099c64a1a3e921c0f26f93d138a4/research/berggren-tetrahedron-local-smith-three-five.md): the determinant factor exposes precisely which local rank drops are possible. Here the two anchored difference valuations similarly give a literal determinant pivot rather than a numerical echo of 3 or 5.
* [July signed-box interference THM-675](https://github.com/eliottcassidy2000/math/blob/9a7e4e701edeacf437de073c0ad14426b536527e/01-canon/theorems/THM-675-signed-box-run-interference-and-the-composed-dichotomy.md): opposite signed local contributions have meaningful coherent cancellation, not an additive deficit. Here the equal-valuation branch adds exactly one valuation digit, proved using the difference between two coordinates.
* [June Helly entropy accounting](https://github.com/eliottcassidy2000/math/blob/16f9f48a61ec90aaa7179dbbdd9e55da698564aa/07-reflections/helly-entropy-accounting-s601.md): separate obstruction rank from witness size. Here two named log coordinates constrain one actual global line even when the unit's size is unknown; no transfer of its proposed asymptotic entropy exponent.

This is a local all-scale nonblindness theorem and a rank-one monitor refinement. It is not a global absolute-shtuka construction or a proof of the five-Fermat-primes conjecture.
