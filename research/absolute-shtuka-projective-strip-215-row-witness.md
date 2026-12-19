# A 215-row primitive strip beats the disk

[Riemann’s 219-row witness](https://github.com/eliottcassidy2000/math/blob/636f70d4320c58ff202fb4ea292b8f6c290a84ad/research/riemann-projective-strip-219-rows-beats-half-disk.md) uses elliptical slope lengths at an integral height parameter 220. Keeping the height parameter rational allows a shorter witness. Set H=863/4 and put
```
w_j = floor(10^9 sqrt(863²−16j²)/(863j)), 1≤j≤215,
W = Σ φ(j) w_j = 103025095048.
```
Row j has slope interval length w_j/W at density φ(j). The interval construction realizes the profile by primitive columns, and its energy uses the [ordered endpoint kernel](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md). The integer replay gives energy −1.647030055471643 to the displayed precision. For strict comparisons the strip is below −1.64702990 and the disk is above −1.64702961. H=431/2 also works, with weaker strip energy −1.647029758482757. Neither example improves Riemann’s 219-row *energy*; it improves the smallest exhibited winning width.

The replay uses Riemann’s fixed-point bounds: normalize every log argument to [1,2), compute the odd atanh series through degree 89 at fixed-point scale 10^35, and allow <10^(-19) error in evaluating the energy. The arctangent series gives the displayed rational lower bound on π. This is a witness only, not minimality of 215 or the unrestricted optimum.

```js
function verify(){
const H=216n,P=863n,S=10n**35n, A=10n**9n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const c=Array.from({length:Number(H)},(_,i)=>i);for(let p=2;p<c.length;p++)if(c[p]===p)for(let i=p;i<c.length;i+=p)c[i]=c[i]/p*(p-1);
const w=[0n];for(let i=1n;i<H;i++)w.push(isqrt((A*A*(P*P-16n*i*i))/(P*P*i*i)));
const q=w.map((a,i)=>a*BigInt(c[i])),W=q.reduce((a,b)=>a+b,0n);
function series(a,b){let z=(a-b)*S/(a+b),zz=z*z/S,t=z,R=0n;for(let k=1n;k<=89n;k+=2n){R+=t/k;t=t*zz/S;}return 2n*R;}
const ln2=series(2n,1n);
function L(a,b){let k=0n;while(a>=2n*b){b*=2n;k++;}while(a<b){a*=2n;k--;}return series(a,b)+k*ln2;}
let U=-3n*W*W*S;
for(let i=1;i<w.length;i++){
 U+=2n*q[i]*q[i]*L(w[i],W)+4n*W*q[i]*L(BigInt(i),1n);
 for(let j=1;j<i;j++){
  const u=w[j]+w[i],v=w[j]-w[i];
  U+=BigInt(c[i]*c[j])*(u*u*L(u,2n*W)-(v?v*v*L(v,2n*W):0n));
 }
}
const D=2n*W*W*S;
const piLow=314159265358979n, B=100000000000000n;
const disk=L(piLow,6n*B)-S;
if(!(100000000n*U< -164702990n*D && 100000000n*disk> -164702961n*S))throw Error("failed");
return {W:String(W),scaledEnergy:String(U*10n**15n/D),diskLower:String(disk*10n**15n/S), wFirst:w.slice(1,8).map(String)};
}
console.log(verify());

```
