# The smaller quarter-phase crop does not transfer by a single seed-normalized conic

The [two-row replacement at T=1](https://github.com/eliottcassidy2000/math/blob/d38e5d87ab78bf31be6e60a1422495bc399c161f/research/collatz-quarter-phase-fourteen-two-row-replacement.md) uses four exceptional products, two per rail. In the convention (4P=yN+\delta) their marked pairs (y,δ) are:
```
plus:  (6192,860),  (6016,1616);
minus: (6192,−600), (6016,−1120).
```
Neither rail's two replacements can be added to the old [phase-5546 synchronized conic](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) by a constant factor rescaling. In fact **no three of the four new normalized products share any one conic of that form at this seed**. This rules out a direct transfer, not other offsets, a different seed, or general Pell factorizations.

For (P_i(v)/P_i(v_0)=1+u_i x+w_i x^2), the [shared-conic criterion](https://github.com/eliottcassidy2000/math/blob/04aef1ad448b41da9a443933ed381643f1c7b450/research/collatz-quarter-phase-synchronized-no-price-four-shared-conic.md) requires the points ((u_i,4w_i-u_i^2)) to lie on a common line. Changing the factor split of (P_i(v_0)) changes neither point coordinate. The explicit arithmetic below evaluates those points from the actual seed product and checks four signed triangle determinants. It also tests all four against the older line. Therefore choosing a more balanced pair of constants cannot repair the conflict in this architecture. To transfer the crop by a conic, vary the products within quotient windows or change how the auxiliary parameter enters the two factors before optimizing their ratios.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>b*c;
const sqrt=n=>{let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const ell=2124n,v0=6145n,y=5546n;
const data=[[2791n,-222n,10531456n,10561427n],[-895n,-650n,10515350n,10574617n]];
const cs=data.map(([k,d,a,b])=>{const f=y*(ell*v0+k)*v0+d;if(f!==4n*a*b)throw Error("seed");return [F(y*(2n*ell*v0+k),f),F(y*ell,f)];});
const [[u,p],[z,q]]=cs, dif=div(sub(u,z),F(2n)),s=div(sub(p,q),dif);
const b1=div(add(s,dif),F(2n)),b2=div(sub(s,dif),F(2n));
const alpha=sub(mul(b1,b1),p),beta=sub(mul(F(2n),b1),u);
if(sub(mul(b2,b2),q).join()!==alpha.join()||sub(mul(F(2n),b2),z).join()!==beta.join())throw Error("shared");

const points=[];
for(let r=0;r<2;r++)for(const [Y,de] of (r?[[6192n,-600n],[6016n,-1120n]]:[[6192n,860n],[6016n,1616n]])){
 const [k]=data[r],D=Y*(ell*v0+k)*v0+de,u=F(Y*(2n*ell*v0+k),D),w=F(Y*ell,D);
 points.push([u,sub(mul(F(4n),w),mul(u,u))]);
}
const D=sub(mul(beta,beta),mul(F(4n),alpha));
for(const [u,y] of points)if(y.join()===add(mul(F(2n),mul(beta,u)),D).join())throw Error('already shares old conic');
function collinear([a,b],[c,d],[e,f]){
 return sub(mul(sub(c,a),sub(f,b)),mul(sub(e,a),sub(d,b)))[0]===0n;
}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<4;k++)if(collinear(points[i],points[j],points[k]))throw Error('triple');

```
