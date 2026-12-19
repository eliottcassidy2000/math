# A 215-row primitive strip beats the half-disk

The [certified 219-row strip](./riemann-projective-strip-219-rows-beats-half-disk.md) remains a stronger numerical upper bound. Its model also yields a winning strip using **four fewer rows**: take elliptical widths from radius 216 instead of 220. On rows i=1,…,215 use weights floor(10⁹√(216²−i²)/(216 i)) and normalize by the sum of totient-weighted widths. Its energy is approximately −1.64703022927. The replay below verifies it is strictly below −1.64703020, against the half-disk above −1.64702961. This is an upper bound on the least winning width, not an assertion of minimality.

The formula is the [saturated-interval endpoint integral](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md). The numerical lead came from sampling fractional ellipse radii between 151.1 and 301.0; no exclusion of lower widths or other profiles is claimed. The certificate uses only integer square roots and log estimates via binary range reduction and the positive atanh series. With fixed scale 10³⁰, each rounded odd power is within four units by contraction by at most 1/9. Including 40 divisions, discarded tail <3⁻⁷⁹, and binary adjustment of magnitude <64, log errors are below 10⁻²⁵. The sum of absolute multipliers is less than 10¹⁰ from w_i≤W and φ(i)≤215, so the margins in the code dominate the rounding errors.

```js
const H=216n,S=10n**30n,Q=10n**9n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const phi=Array.from({length:Number(H)},(_,i)=>i);for(let p=2;p<phi.length;p++)if(phi[p]===p)for(let j=p;j<phi.length;j+=p)phi[j]=phi[j]/p*(p-1);
const w=[0n];for(let i=1n;i<H;i++)w.push(isqrt(Q*Q*(H*H-i*i)/(H*H*i*i)));
const a=w.map((x,i)=>x*BigInt(phi[i])),W=a.reduce((x,y)=>x+y,0n);
function series(n,d){let z=(n-d)*S/(n+d), zz=z*z/S,t=z,V=0n;for(let k=1n;k<=79n;k+=2n){V+=t/k;t=t*zz/S;}return 2n*V;}
const ll=series(2n,1n);
function L(n,d){let k=0n;while(n>=2n*d){d*=2n;k++;}while(n<d){n*=2n;k--;}return series(n,d)+k*ll;}
let U=-3n*W*W*S;
for(let i=1;i<w.length;i++){
 U+=2n*a[i]*a[i]*L(w[i],W)+4n*W*a[i]*L(BigInt(i),1n);
 for(let j=1;j<i;j++){let u=w[i]+w[j],v=w[j]-w[i];
 U+=BigInt(phi[i]*phi[j])*(u*u*L(u,2n*W)-(v?v*v*L(v,2n*W):0n));}
}
const D=2n*W*W*S;
if(10n**8n*U>= -164703020n*D)throw Error("strip");
if(10n**8n*(L(314159265358979n,600000000000000n)-S)<= -164702961n*S)throw Error("disk");
console.log({W:String(W),stripScaled1e15:String(U*10n**15n/D)});

```
