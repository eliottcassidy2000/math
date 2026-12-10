# A fixed conductor-five GRH prime sign on (X,256X/49)

This shortens [Gauss's fixed sign on (X,8X)](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69) without reintroducing any extra frequency filter or adjustable real-axis switch. It uses the same conductor-five zero intervals and exact tail bound. **The resulting prime inequality is still open unconditionally.**

Write χ(p)=(p/5), F(X)=Σ_(p>X) χ(p)p^(−2)(1−X/p)², and let D_a F(X)=F(aX). Choose
`a₀=(10/7)²,  a₁=(33/25)²,  a₂=(40/33)²,`
and define the one fixed expression
`H=(1−D_(a₀))(1−a₁^(−1)D_(a₁))(1−a₂^(−2)D_(a₂)) F.`
Then GRH for L(s,χ) is equivalent to H(X)≤0 for every sufficiently large integer X. The only primes entering H lie strictly between X and `a₀ a₁ a₂ X=(256/49)X`, with zero terms at the endpoints. This is about 34.7% shorter in dilation-radius ratio than the earlier value 8, without doubling the number of sign readings.

## Arithmetic reduction

The three factors kill monomials of degrees 0,1,2 respectively, so primes above the largest knot cancel exactly; primes below the smallest do not appear. In the compact prime-sign proof the only filter change is from equal to unequal dilations. The multiplier is now
`M(s)=B(s,3) Π_(j=0)^2 (1−a_j^(−s−j)).`
Its non-beta zeros are on Re(s)=−j, so none hides an off-line L-zero in the detection strip 1<Re(s)<3/2. The no-real-zero convexity argument for χ remains unchanged. The finite dilation expression also retains the integer-to-real derivative bound. Consequently the same Landau converse applies.

## Certified budget

At σ=3/2 the ratios d_j=a_j^(−σ−j) are exactly rational. For an ordinate γ, the normalized squared amplitude of each factor is (1+d_j²−2d_j cos(γ log a_j))/(1−d_j)². Evaluate this at the first 24 certified positive ordinate brackets from the earlier coefficient table, using outward bounds on the cosines; include both signs. The resulting normalized sum is <0.473242. The remaining inverse-cubic tail is <0.0003 by the inherited zero-count estimate at 55, and multiplying it by (105/8)Π(1+d_j)/(1−d_j) costs <0.022825. The exact total is bounded above by 0.496067, in particular <0.497. This is strictly below the 1/2 prime-square bias, proving the forward implication under GRH with no other filters.

Unlike the equal-dilation bound, this computation retains all three cosine ratios on every checked ordinate. The finite replay uses only rational operations: logs via the positive atanh series, cosine with a Taylor remainder and a Lipschitz interval enlargement, and integer bisection for an upper square root. It does not recompute the L-zero intervals or claim a numerical threshold for the prime sign.

```js
const S=10n**24n,D=1000n;
const g=[6648,9831,11958,16033,17566,19540,22227,24588,26776,28461,29707,33000,34728,35868,38129,39560,41842,44031,45427,46492,48345,51087,52125,53830].map(BigInt);
const ps=[[10n,7n],[33n,25n],[40n,33n]];
const add=([a,b],[c,d])=>[a*d+c*b,b*d],mul=([a,b],[c,d])=>[a*c,b*d];
const div=([a,b],[c,d])=>[a*d,b*c],sub=([a,b],[c,d])=>[a*d-b*c,b*d],up=(n,d)=>(n+d-1n)/d;
const sq=x=>mul(x,x),one=[1n,1n];
const ds=ps.map(([p,q],j)=>[q**BigInt(3+2*j),p**BigInt(3+2*j)]);
const hh=ps.map(([p,q])=>{
 const u=p-q,v=p+q;let s=0n;
 for(let j=1n;j<=45n;j+=2n)s+=4n*S*u**j/(j*v**j);
 const tail=up(4n*S*u**47n,47n*v**45n*(v*v-u*u));
 return [s,s+23n+tail];
});
function cosLower(x,range){
 let ans=0n,fac=1n;
 for(let j=0;j<=100;j++){
   if(j)fac*=BigInt((2*j-1)*(2*j));
   const k=BigInt(2*j),a=S*x**k/(fac*S**k);
   ans+=j%2?-a:a;
 }
 fac*=201n*202n;
 const lb=ans-101n-up(S*x**202n,fac*S**202n)-range;
 return lb< -S? -S:lb;
}
function sqrtUp([a,b]){
 let l=0n,h=4n*S;if(h*h*b<a*S*S)throw Error('too high');
 while(h-l>1n){const m=(l+h)/2n;if(m*m*b<a*S*S)l=m;else h=m;}
 return h;
}
let finite=0n;
for(const t of g){
 let v=sq([105n,4n]);
 for(const m of [3n,5n,7n])v=div(v,[4n*t*t+m*m*D*D,4n*D*D]);
 for(let j=0;j<3;j++){
   const [lo,hi]=hh[j],x=lo*t/D,y=up(hi*(t+1n),D),c=[cosLower(x,y-x),S],d=ds[j];
   v=mul(v,div(sub(add(one,sq(d)),mul([2n,1n],mul(d,c))),sq(sub(one,d))));
 }
 finite+=sqrtUp(v);
}
let tail=[315n,80000n]; // (105/8)·0.0003
for(const d of ds)tail=mul(tail,div(add(one,d),sub(one,d)));
const total=finite+up(tail[0]*S,tail[1]);
if(total*1000n>=497n*S)throw Error('budget');
console.log({finite:String(finite),tail:String(up(tail[0]*S,tail[1])),total:String(total),scale:String(S)});
```
