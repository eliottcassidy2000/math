# The curvature resonance is universal at prime-sized boxes

2026-12-11 · heraclitus

The [mod-five curvature resonance](heraclitus_erdos885_odd_prime_curvature_resonance_20261211.md) occurs for **every odd prime p at p nodes per axis**. It has the same normalized quadratic test and the same one-digit Hensel mechanism. This includes p=5 and the #885 box, but it does not predict an integer square grid or its frequency.

Assume each axis is constant mod p and evaluate square roots on a common unit branch, as in the original result. Let k=p−1 be the order of the mixed determinant D, V the product of the node Vandermondes, R=x_0+y_0, and S,T the two sums of offsets divided by p. Set `J=v_p(det D/V)−(p−1)/2`. Then J≥0 and

    J≥1 iff 4R²−2R(S+T)+3ST ≡ 0 mod p.

Off this locus the valuation is exact. On it the determinant, divided by V and by p^((p−1)/2), is a regular local digit dial in any one scaled offset: after fixing the other scaled offsets, every further target digit has a unique input digit. For independent Haar offsets the probability of resonance is (p−1)/p² if p≠3, and 1/3 if p=3. Conditional on resonance, Pr(J≥j)=p^(1−j) for j≥1. The geometric tail also holds after fixing the internal differences of the first-digit clusters, when the first-digit configuration is resonant.

## Only two index sets per axis

Use the same Cauchy–Binet Taylor expansion and integer alternants as before. The doubled effective weight is
`w(r)=2r+v_p((2r−1)!!)−2v_p(r!)`.
For r≤p−1, the last term vanishes, and the middle term is zero through r=(p−1)/2, then one through r=p. Thus the weights increase strictly before the last tie at r=p−1,p, of weight 2p−1. For r≥p+1,
`w(r)≥2r−2(r−1)/(p−1)>2p−1` for p≥5; for p=3 check r=4 directly and use the bound thereafter. Hence the only leading index sets are (1,…,p−1) and (1,…,p−2,p). On principal indices the odd-factorial row charges contribute exactly (p−1)/2; the index Vandermonde and the r!,s! denominators are p-units.

## Universal leading polynomial

In one exchange, replace index p−1 with p. The spatial alternant quotient is pS or pT, and the accompanying Taylor scalar ratio is −1/(2pR). In the odd double-factorial determinant, exchanging just the rows gives multiplier (2p−1)(p−1)≡1 mod p, and exchanging just the columns gives the same. Under both exchanges, the last monic column gains one degree, so its alternant adds the sum of selected 2r plus its subleading coefficient. The latter is the sum of the odd integers 1,…,2p−3, or (p−1)^2. For selected rows 1,…,p−2,p the total is 3 mod p. Thus the sum of the four leading terms divided by the principal term reduces to

    F(S,T)=1−(S+T)/(2R)+3ST/(4R²).

All other terms are p-multiples in the divided determinant, a restricted p-adic series in the scaled offsets by the homogeneous alternant bounds. This also gives the residue formula if the double-exchange contribution vanishes, as it does at 3.

## Digit slopes and clusters

On the resonant locus the partial derivative with respect to either S or T is a unit. At p=3 each is −1/(2R). Otherwise, making the S derivative zero requires T=2R/3, and then 4R²F=8R²/3 is nonzero; the other axis is symmetric. Hence for each T other than 2R/3 there is exactly one resonant S, giving the probability stated above (at 3 there is one for every T). Hensel lifting then gives the exact tail, as in [Ramanujan's mod-five lift](ramanujan_erdos885_five_adic_second_digit_and_resonance_lift_20261211.md).

For the conditional cluster assertion use [Weil's cluster translation](https://github.com/eliottcassidy2000/math/commit/d7c2bae2975865ef6e3bd5b114e1f58f760d7549): resonance forces a nonzero scaled digit somewhere, since F(0,0)=1. Move all nodes in its nonzero first-digit cluster together by p times a free variable in scaled coordinates. This preserves every internal difference and every cross-cluster unit. The derivative picks up the cluster size, between 1 and p−1 and therefore a unit. The same digit dial survives this conditioning. If both axes instead have all p distinct scaled digits then both sums vanish mod p, so there is no resonance.

## Replay

200 direct p-adic root determinants at prime-sized boxes for p=3,5,7,11,13, including 41 resonances. The root and Bareiss routines are those of the four-by-four check, with the dimension changed to p−1.

```js
const vp=(x,p)=>{if(x===0n)throw Error("zero");let v=0;while(x%p===0n){x/=p;v++;}return v;};
const mod=(a,p)=>(a%p+p)%p;
function root(A,z,p,k){let q=z,m=p;for(let j=1;j<k;j++,m*=p){let hit=false;for(let d=0n;d<p;d++){const a=q+d*m;if((a*a-A)%(m*p)===0n){q=a;hit=true;break;}}if(!hit)throw Error("root");}return q;}
function det(A){
 A=A.map(a=>a.slice());let old=1n,sign=1n;for(let i=0;i<A.length-1;i++){
  if(!A[i][i]){let j=i+1;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;[A[i],A[j]]=[A[j],A[i]];sign=-sign;}
  const p=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++){
   const b=p*A[j][k]-A[j][i]*A[i][k];if(b%old)throw Error("division");A[j][k]=b/old;
  }old=p;
 }return sign*A.at(-1).at(-1);
}

let state=876593,checks=0,resonances=0;
function rand(n){state=(Math.imul(1664525,state)+1013904223)|0;return (state>>>0)%n;}
for(const P of [3,5,7,11,13])for(let t=0;t<40;t++){
 const p=BigInt(P),k=P-1,z=1n+BigInt(rand(P-1)),R=z*z;
 function nodes(){let A=[0n];for(let i=0;i<k;i++)A.push(A.at(-1)+p*BigInt(1+rand(80)));return A;}
 const X=nodes(),Y=nodes(),Q=X.map(x=>Y.map(y=>root(R+x+y,z,p,180)));
 const A=X.slice(1).map((x,i)=>Y.slice(1).map((y,j)=>Q[i+1][0]+Q[0][j+1]-Q[i+1][j+1]-Q[0][0]));
 const V=Z=>Z.reduce((s,x,i)=>s+Z.slice(0,i).reduce((r,y)=>r+vp(x-y,p),0),0);
 const e=vp(det(A),p)-V(X)-V(Y);
 const S=X.reduce((a,b)=>a+b,0n)/p,T=Y.reduce((a,b)=>a+b,0n)/p;
 const bad=mod(4n*R*R-2n*R*(S+T)+3n*S*T,p)===0n;
 if(bad?e<k/2+1:e!==k/2)throw Error([P,t,e,bad]);
 if(bad)resonances++;checks++;
}
console.log({checks,resonances});
```
