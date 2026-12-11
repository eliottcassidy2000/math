# Any number of five-cube marks at a shared centre: exact local collision moments

2026-12-11. Extend the [two-mark shared-centre law](lagrange_pollock_five_cube_shared_centre_collision_20261211.md) to any fixed integer k≥2. This uses independent **local** norm draws at the same centre, not the off-diagonal problem for correlated norms in the integers. The limiting three-mark collision factors are **113/62 at 2** and **71933/44165 at 3**. For every k the leading finite-depth correction is still of order p^(−5h/3), with an explicit multiplier from the two-mark correction. The exact finer terms have exponents 1+j/3, 2≤j≤k.

## A one-mark fixed point

Fix a unit m; a common translate can be suppressed, so one mark is X=w³+6mK as in the two-mark note. At 3 the K distribution is unit invariant. At 2 changing m modulo 4 either preserves the K distribution or reflects it, and w³ is symmetric, so every collision moment is unchanged. Use m=1 for calculation.

Set (a,s,H)=(1,3,5) at p=2 and (2,6,6) at p=3. The simultaneous event that w is divisible by p^a and K by p^s has probability p^(−4a). After dividing X by p^s on that event the law is unchanged. On the complementary event the one-mark distribution is a mixture of uniform cosets modulo p^H, by the same shallow-variable argument as for two marks. For example at 2, a norm with valuation at most two becomes a Haar coset modulo at most 2^5 after scaling by 6; at 3, the possible low (K) valuations 0,2,4 give modulus at most 3^6. Let g be the density of this complementary subprobability, constant on those cosets. Iterating the fixed point gives a uniformly convergent series for the full Haar density f:

    f(x)=g(x)+ρ·1_(p^s|x) f(x/p^s),     ρ=p^(−a).

In particular f(0)=g(0)/(1−ρ); the exact coarse residue calculation below gives f(0)=1 at both primes. Let f_h be the average of f on each class modulo p^h. Then

    p^((k−1)h) Pr(k marks all agree mod p^h) = ∫ f_h^k.

## Exact moment and correction laws

Put l=s·ceil(H/s). Outside the ball p^l Z_p and on the boundary annulus p^l Z_p minus p^(l+s)Z_p, f is read by finitely many coarse values of g. For x in the boundary annulus the inner annuli satisfy

    f(p^(sj)x)=f(0)+ρ^j(f(x)−f(0)),    j≥0.

Indeed g is already constant on p^l Z_p. If a boundary class of Haar weight w has density z, its contribution across all inner annuli to the k-th moment is consequently

    w Σ_(j=0)^k binom(k,j) f(0)^(k−j)(z−f(0))^j / [1−p^(−s)ρ^j].

The outside classes have the direct contribution w z^k. This yields a rational exact moment for every fixed integer k.

To track finite precision, set δ_j(h)=∫(f−f(0))^j−∫(f_h−f(0))^j. When h≥H, averaging the fixed-point equation gives the identical equation with f_h on the left and f_(h−s) on the right. The two densities agree outside p^(sJ)Z_p where J=1+floor((h−H)/s), by iterating until the first indivisible coordinate. Hence for h≥H+l the difference for h−s is confined to p^l Z_p. In the fixed-point formula changing x=p^s y, both centered densities there acquire the single multiplier ρ, since g(p^s y)=g(0). Outside this support the integrands agree. Thus, for h≥H+l,

    δ_j(h)=p^(−s)ρ^j δ_j(h−s).

The terms j=0 and j=1 vanish exactly. Expanding ordinary k-th powers about f(0)=1 predicts a finite sum of depth-periodic terms with decay exponents 1+j/3 for 2≤j≤k; a periodic coefficient is allowed to vanish. In particular

    ∫ f^k−∫ f_h^k = binom(k,2)[∫ f²−∫ f_h²]+O_k(p^(−2h)).

The two-mark result shows the bracket has strictly positive periodic leading coefficient and magnitude comparable to p^(−5h/3). This explains why the collision exponent does not grow with the number of marks, even though the probability that *all* marks go down one deeper scaling block does shrink with k.

## Integer replay

At h≤H, each of the p^h residue probabilities for w is p^−h, and the K weights use denominator p^h at 2 and 3p^h at 3. Convolution gives the coarse density f_H, and g follows by subtracting ρ f_(H−s) supported on multiples of p^s. Evaluate the finite outside and boundary histograms and sum the geometric series above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return[a/g,b/g];};
const add=([a,b],[c,d])=>F(a*d+c*b,b*d),mul=([a,b],[c,d])=>F(a*c,b*d),sub=([a,b],[c,d])=>add([a,b],[-c,d]);
const div=([a,b],[c,d])=>F(a*d,b*c),pw=([a,b],j)=>[a**BigInt(j),b**BigInt(j)];
function density(p,h){
 const M=p**h;if(!h)return [1n,[1n]];
 const U=Array(M).fill(0),W=Array(M).fill(0),V=Array(M).fill(0);
 for(let w=0;w<M;w++)W[(w*w*w)%M]++;
 for(let k=0;k<M;k++){let u=k,j=0;while(u&&u%p===0){u/=p;j++;}
  const wt=p===3?(k===0?(h%2?1:3):(j%2?0:4)):(!k||j===h-1?1:u%4===1?2:0);
  U[6*k%M]+=wt;}
 for(let a=0;a<M;a++)if(U[a])for(let b=0;b<M;b++)if(W[b])V[(a+b)%M]+=U[a]*W[b];
 return [BigInt((p===3?3:1)*M),V.map(BigInt)];
}
function report(p,kmax){
 const [a,s,H]=p===2?[1,3,5]:[2,6,6],l=Math.ceil(H/s)*s,J=l/s;
 const [den,fh]=density(p,H),[den2,fl]=density(p,H-s);const PA=BigInt(p**a);
 const GD=den*den2*PA;
 const g=fh.map((x,i)=>x*den2*PA-(i%p**s===0?fl[i/p**s]*den:0n));
 const D=GD*PA**BigInt(J),M=p**H,L=p**(H+l),B=p**l,next=p**(l+s),S=BigInt(p**s);
 const outside=new Map(),annulus=new Map();
 for(let i=0;i<L;i++){if(i%next===0)continue;let z=0n,y=i;
  for(let j=0;;j++){z+=g[y%M]*PA**BigInt(J-j);if(y%(p**s)!==0)break;y/=p**s;}
  const m=i%B?outside:annulus;m.set(z,(m.get(z)||0n)+1n);
 }
 const C=F(g[0]*PA,GD*(PA-1n)), choose=(n,j)=>{let r=1n;for(let k=1;k<=j;k++)r=r*BigInt(n-k+1)/BigInt(k);return r;};
 const ans=[];
 for(let k=1;k<=kmax;k++){
  let ret=F(0n);for(const [z,w] of outside)ret=add(ret,mul(F(w,L),pw(F(z,D),k)));
  for(const [z,w] of annulus)for(let j=0;j<=k;j++){
    const t=mul(mul(F(choose(k,j)),pw(C,k-j)),pw(sub(F(z,D),C),j));
    ret=add(ret,mul(mul(F(w,L),t),div(F(1n),sub(F(1n),F(1n,S*PA**BigInt(j))))));}
  ans.push(ret);
 }
 return {a,s,H,l,C,ans,outside:outside.size,annulus:annulus.size};
}
const show=x=>x.map(String).join("/");
const expected={2:["1/1","79/62","113/62","22843/7874"],
                3:["1/1","151/121","71933/44165","103958711/48272345"]};
for (const p of [2,3]){
 const Q=report(p,4);
 if(show(Q.C)!=="1/1"||Q.ans.map(show).join()!==expected[p].join())throw Error(p);
 console.log(p,Q.ans.map(show));
}
```
