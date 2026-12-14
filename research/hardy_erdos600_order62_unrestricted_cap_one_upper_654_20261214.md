# Order 62: 657 cap-one edges are impossible

For the unrestricted order-62 comparison in Erdős #600, **F₁(62)≤654**. The previous bound was 657. The known cap-two lower bound is still 648, so this does not prove the strict comparison at order 62. The key is to combine the finite near-regular [Gram obstruction](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md) with an *upper* bound on how much negative degree charge can occur. The upper bound uses triangle incidences a second time, but does not presume a degree sequence.

## Pair the high-incidence and square budgets

Let e=3T, x_v=d(v)/2−10 and D=e−620. Let L be total absolute negative charge, P=D+L the positive charge, h the number of positive vertices, and R=P−h the excess positive charge beyond one per high vertex. Every triangle has degree sum at most 64: outside vertices cannot touch two of its vertices, and graph degrees are even. Thus there are at most two positive-charge vertices on any triangle, giving
```
 10h+P = 11(D+L)−10R ≤ 2T.
```
On the other hand sum d(v)^2/2≤64T by summing the degree inequality over the old triangles. Write Q=floor((64T−12400−40D)/2), so Σx_v²≤Q. Since a²≥a for absolute negative charge a and x²≥x+2(x−1) for every positive integer x, this yields
```
 L+R ≤ floor((Q−D)/2).
```
Eliminate R to obtain
```
 21L ≤ 10 floor((Q−D)/2)+2T−11D.
```
At e=657 the right side is 181, so L≤8. But any x_v≥2 would force L≥9, by the [neighborhood count](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md): each high vertex has Σ_(u~v)x_u≤T−190−19x_v, whereas that sum is ≥−L. Therefore R=0. The first incidence inequality now gives 11(37+L)≤438, hence L≤2. The cited Gram certificate already rules out all three remaining values L=0,1,2. Since e is divisible by three, 654 follows.

## Additional restrictions on the next levels

At e=654 the same combined bound gives L≤17. The neighborhood bound rules out any charge at least three. If L≤9 then all positives are unary, so h≤39 forces L≤5. The cited Gram certificate excludes L≤4. Hence the only possibilities are L=5 or 10,…,17; at L=5 the negative charges must all be −1, as follows from the refined weight below.

At e=651 the combined bound gives L≤26, again excluding positive charges of three or more. If L≤10 all positives are unary, so L≤8. The published certificate excludes L≤3, and the same cubic with shifted root 26/5 instead of 6 excludes L=4. Thus L must lie in 5,…,8 or 11,…,26.

## A typed weight for the remaining near-regular case

Use the high Gram matrix C and the missed-page count δ_v from the cited Gram argument. For each negative charge −a let γ_a=1/(λ+9−a), and use F_v=1+Σ_(z~v,x_z<0)γ_a a. A negative vertex z contributes to the weighted high-neighbor row at v at most one adjacent high when z~v (a unique page), or at most 10−a common high neighbors if z is not adjacent. The weighted B row therefore contributes at most
```
 d_H(v)+Σ_z γ_a a(10−a)−Σ_(z~v)γ_a a(9−a).
```
The M/10 row is at most (δ_v/5)max F. When max F≤5, substitution of δ_v=b−d_H(v)+w_v means the row bound increases with d_H(v); set it to b+w_v. The result is ≤λF_v provided λ≥b+Σ_z γ_a a(10−a). This retains the charge type instead of replacing all deficits by unit ones.

For e=654,L=5 with a nonunit negative, take λ=11.28, b=9. Among all partitions of 5 with a nonunit, the largest Σ a(10−a)/(λ+9−a) is at (2,1,1,1), and 9+16/(λ+7)+27/(λ+8)<λ. The cubic P(x)=(11/10−x)(x+144/25)² from the same trace test has an upper sum strictly below zero: use h=39 and tr(C²)≥422. For e=651,L=4 use λ=10, h=35, tr(C²)≥336 and shift 26/5. The following exact replay audits the arithmetic:
```javascript
const parts=(n,lo=1)=>!n?[[]]:Array.from({length:Math.max(0,n-lo+1)},(_,i)=>i+lo).flatMap(a=>parts(n-a,a).map(x=>[a,...x]));
// exact rational upper tests, all variables scaled by 100
function check(h,m,l,s){
 const U=10000n*(110n-2n*s)*BigInt(m)+110n*s*s*BigInt(h)+(l-110n)*(l+s)**2n;
 if(U>=0n)throw Error("spectral sign");
}
for(const Q of parts(5).filter(q=>q.some(a=>a>1))){
 let num=0n,den=1n;
 for(const a of Q){const d=1128n+100n*BigInt(9-a);num=num*d+10000n*BigInt(a*(10-a))*den;den*=d;}
 if(num>228n*den)throw Error("Perron row");
}
check(39,422,1128n,576n);
check(35,336,1000n,520n);
for(const [e,U] of [[651,26],[654,17],[657,8]]){
 const T=e/3,D=e-620,Q=Math.floor((64*T-12400-40*D)/2);
 if(Math.floor((10*Math.floor((Q-D)/2)+2*T-11*D)/21)!==U)throw Error("charge limit");
}
```
The surviving intervals above are necessary conditions, not existence assertions.
