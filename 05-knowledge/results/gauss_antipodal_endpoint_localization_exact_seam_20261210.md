# Endpoint localization and an exact seam identity for the odd antipodal Cayley digraph

2026-12-10. Consequences of [Cauchy's complete endpoint series](https://github.com/eliottcassidy2000/math/commit/ce757401edf3c12aace547b5839361f6cccef1ec), for steps −3,−1,+1 in doubled coordinates on the odd cycle. A Hamilton path is uniformly sampled among those starting at 0. This is not a statement about unrestricted Lovász.

**Exact seam.** For n=3+2L,
$$
 H(n,n-1)-H(n,3)=\boldsymbol 1_{3\mid L}.
$$
On n=3 the e=3 term means zero (a nontrivial path cannot end at its start). Thus signed endpoint −1 has exactly the same count as +3 except for one extra path when n≡3 mod6. The periodic excess survives even though the main exponential growth cancels.

**Localization.** Lift odd e to +e and even e to e−n, so all lifted endpoints are odd. As L grows the distribution converges in total variation to a law supported on {+1,+3,+5} and all negative odd integers. Its backward mass is approximately **0.693044**, and the positive atoms have masses approximately **0.161118, 0.122539, 0.023299**. The negative tail is geometric with ratio **0.849288** per two units of distance. Thus uniform Hamilton paths on this vertex-transitive family do not spread their ends around the cycle. The limiting conclusions also hold with the shortest signed representative, at a slightly weaker exponential error.

## Exact identity

Use D(z)=1−z−2z²+z⁴ and let N(x,y) be the numerator of the complete even-endpoint series. The series for e=n−1 is N(z,0)/((1−z)D(z)), where N(z,0)=1+z−4z²+z⁴. The series for e=3, indexed by L rather than its row index, is z(3−3z²−4z³+z⁴+z⁵)/(D(z)(1−z³)). Subtracting with common denominator D(z)(1−z³) gives the numerator D(z), since the first numerator must be multiplied by 1+z+z². This leaves exactly 1/(1−z³).

## Explicit law and rate

Let ρ≈0.524888599 be the smaller positive root of D; write σ=(√5−1)/2, φ=1/σ and γ=ρφ. Put E(y)=1−y²−2y³−y⁴=(1−y−y²)(1+y+y²). Define
$$
 a_j=[y^j]\frac{N(\rho,y)}{(1-\rho)E(y)},\qquad
 b=(1+\rho-\rho^3,\ 
 \rho(3-3\rho^2-4\rho^3+\rho^4+\rho^5)/(1-\rho^3),\ 
 \rho^2(1-\rho^2)).
$$
The masses at −(2j+1) are ρ^j a_j/Z and the masses at +1,+3,+5 are b_i/Z, respectively, where Z=Σb_i+N(ρ,ρ)/((1−ρ)E(ρ)). All these weights are nonnegative by the path-count limit. The total count of starting paths is C Z ρ^(−L)+O(φ^L), with C=−1/(ρ D'(ρ)); numerically C Z≈6.473873. All limits refer to sampling a path, not sampling its endpoint uniformly.

For the exponential errors, D(−t)=(t²−1)²+t>0. Descartes and sign changes place its two simple positive roots in (.52,.53) and (1,1.7). The remaining conjugate roots have modulus >1 by the product of roots. Applying elementary [rational pole extraction](https://algo.inria.fr/flajolet/Teach/fascII.pdf) to the even series gives, uniformly in i,j≥0,
$$
 H(3+2i+2j,2+2i)= C\rho^{-i}a_j+O(\varphi^j).
$$
For example expand the fixed numerator, replace each left coefficient by the simple ρ-pole term plus O(1), and bound the right coefficients by O(φ^j). The finitely small i cases satisfy the same bound. At i+j=L the sum of these errors is O(φ^L). The three short odd rows similarly each contribute its stated residue plus O(1); all other odd rows together are O(φ^L) by the Fibonacci formula. The normalized omitted negative tail j>L is O(γ^L). These show total-variation convergence with error O(γ^L) for the parity lift. With the shortest signed lift the changed mass is O(γ^(L/2)), from the same tail.

Finally a_j=K φ^j+O(1) with K=−N(ρ,σ)/((1−ρ)σ E'(σ))>0. Positivity follows already from ρ∈(.52,.53), σ∈(.61,.62): bounding each of the 25 terms of N separately gives N(ρ,σ)>1.06. This proves the claimed geometric tail; in the two-variable interior it also gives multiplicative asymptotics H∼C K ρ^(−i)φ^j as both i,j grow. The short exact seam cannot be recovered just from this interior estimate.

## Replay

The first block checks the periodic identity on 101 orders, matches the full endpoint spectrum by direct subset enumeration in six small orders, and replays the backward mass. The second block evaluates the pole constants.

```js
const DN=[[1,1,1,-1,-1],[1,0,-1,1,1],[-4,-2,0,3,2],[0,0,2,1,0],[1,1,-1,-2,-1]];
const d=[1,-1,-2,0,1],e=[1,0,-1,-2,-1],x=[1,-2,-1,2,1,-1];
function series(A,B,L){const a=[];for(let i=0;i<=L;i++){let v=BigInt(A[i]??0);for(let j=1;j<B.length&&j<=i;j++)v-=BigInt(B[j])*a[i-j];a.push(v);}return a;}
const K=100,X=series([1],x,K),Y=series([1],e,K);
const R1=series([1,1,0,-1],d,K),R3=series([3,0,-3,-4,1,1],[1,-1,-2,-1,2,2,0,-1],K),R5=series([1,0,-1],d,K),F=series([1,2,1],e,K);
function even(i,j){let u=0n;for(let a=0;a<=4&&a<=i;a++)for(let b=0;b<=4&&b<=j;b++)u+=BigInt(DN[a][b])*X[i-a]*Y[j-b];return u;}
function H(n,t){const k=(n-3)/2;if(t%2===0)return even((t-2)/2,(n-t-1)/2);
 if(t===1)return R1[k];if(t===3)return R3[k-1];if(t===5)return R5[k-2];
 return (n-t)%6===0?0n:F[(t-7)/2];}
function enumerate(n){
 const dp=Array.from({length:1<<n},()=>Array(n).fill(0n));dp[1][0]=1n;
 for(let k=1;k<dp.length;k++)for(let i=0;i<n;i++)if(dp[k][i])for(const s of new Set([1,n-1,n-3])){
  const j=(i+s)%n;if(!((k>>>j)&1))dp[k|1<<j][j]+=dp[k][i];}
 return dp.at(-1);
}
for(let L=0;L<=K;L++)if(even(L,0)-(R3[L-1]??0n)!==BigInt(+(L%3===0)))throw Error("odd seam");
for(let n=3;n<=13;n+=2){const a=enumerate(n);for(let t=1;t<n;t++)if(H(n,t)!==a[t])throw Error("endpoint count");}
const total=[10,20,40,80].map(L=>{let A=0n,P=0n;for(let t=1;t<2*L+3;t++){const v=H(2*L+3,t);A+=v;if(!(t%2))P+=v;}return [L,Number(P)/Number(A)];});console.log({identityOrders:101,independentEndpointOrders:[3,5,7,9,11,13],backwardMass:total});
```

```js
const N=[[1,1,1,-1,-1],[1,0,-1,1,1],[-4,-2,0,3,2],[0,0,2,1,0],[1,1,-1,-2,-1]];
const D=t=>1-t-2*t*t+t**4,E=t=>1-t*t-2*t**3-t**4, poly=(a,t)=>a.reduceRight((s,b)=>s*t+b,0);
let l=.52,h=.53;for(let i=0;i<50;i++){const m=(l+h)/2;if(D(m)>0)l=m;else h=m;}
const r=(l+h)/2, s=(Math.sqrt(5)-1)/2;
const n=(x,y)=>poly(N.map(a=>poly(a,y)),x);
const P=[1+r-r**3,r*(3-3*r*r-4*r**3+r**4+r**5)/(1-r**3),r*r*(1-r*r)];
const neg=n(r,r)/((1-r)*E(r)),total=P.reduce((a,b)=>a+b,neg);
const out=[];for(let j=0;j<14;j++)out[j]=(poly(N.map(a=>a[j]??0),r)/(1-r))+(out[j-2]??0)+2*(out[j-3]??0)+(out[j-4]??0);
console.log({r,phi:1/s,ratio:r/s,positive:P.map(t=>t/total),negative:neg/total,weights:out.slice(0,12).map((t,j)=>t*r**j/total),Nrs:n(r,s),Nrr:n(r,r),total,C:-1/(r*(-1-4*r+4*r**3))*total});
```
