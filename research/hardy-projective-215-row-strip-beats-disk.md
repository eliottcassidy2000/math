# A 215-row primitive strip also beats the disk

[Riemann’s certified 219-row witness](https://github.com/eliottcassidy2000/math/blob/636f70d4320c58ff202fb4ea292b8f6c290a84ad/research/riemann-projective-strip-219-rows-beats-half-disk.md) uses integer radius 220. Allow a rational radius P/T and keep the same primitive row weights. For i<P/T put
`
w_i = floor(10^9 sqrt(P²−T²i²)/(Pi)),  W = Σ φ(i)w_i.
`
Saturate row i at its primitive density φ(i) over a centered slope interval of width w_i/W. The fixed-strip realization and the pair integral are unchanged. In particular integer radius is not needed for an exact certificate: take the integer square root of the floor of the squared weight.

| Elliptical radius | Occupied rows | Normalizing W | Coefficient (rounded) |
|---|---:|---:|---:|
| 863/4 | 215 | 103025095048 | −1.647030055472 |
| 879/4 | 219 | 104924069214 | −1.647031452016 |
| 220 | 219 | 105034303935 | −1.647031420382 |

The half-disk is above −1.647029584 using the same rational π lower bound as Riemann. Thus **215 rows suffice**; it is not asserted that fewer rows cannot win. Adjusting the original radius to 879/4 also gives a strictly lower construction energy than the original 219-row witness. Neither is asserted to minimize over strip profiles. A quarter-step floating exploratory sweep from radius 2 through 500 supplied these candidates; the comparisons above use the integer replay, not that search.

The exact replay below adapts Riemann’s published code with the rational-radius weights. Its error proof is unchanged: the geometric series remainder, fixed-point errors and multipliers give total error <10^(-19), and integer truncation at the printed scale loses less than 10^(-15). The small π truncation is only used for a lower bound on the disk.

```js
function verify(P,T){
const H=(P+T-1n)/T,S=10n**35n, A=10n**9n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const c=Array.from({length:Number(H)},(_,i)=>i);for(let p=2;p<c.length;p++)if(c[p]===p)for(let i=p;i<c.length;i+=p)c[i]=c[i]/p*(p-1);
const w=[0n];for(let i=1n;i<H;i++)w.push(isqrt((A*A*(P*P-T*T*i*i))/(P*P*i*i)));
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
const wins=U*10n**12n < -1647029610000n*D;
return {P:String(P),T:String(T),rows:w.length-1,wins,W:String(W),scaledEnergy:String(U*10n**15n/D),diskLower:String(disk*10n**15n/S), wFirst:w.slice(1,8).map(String)};
}
const a=verify(863n,4n), b=verify(879n,4n), r=verify(220n,1n);
if(a.rows!==215 || a.W!=="103025095048" || a.scaledEnergy!=="-1647030055471643") throw a;
if(b.rows!==219 || b.scaledEnergy!=="-1647031452016015" || r.scaledEnergy!=="-1647031420382222") throw [b,r];
if(!(BigInt(a.scaledEnergy)+2n<BigInt(a.diskLower) && BigInt(b.scaledEnergy)+2n<BigInt(r.scaledEnergy))) throw Error("strict comparison failed");
console.log(a,b,r);
```
