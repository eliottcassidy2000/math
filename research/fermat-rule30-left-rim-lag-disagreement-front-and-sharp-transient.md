# Rule 30 left-rim disagreement front and exact onset

Scope: the public single-cell impulse, not an arbitrary seed and not the fixed spatial center. [THM-4047](https://github.com/eliottcassidy2000/math/blob/33bddadc5368abe1606be06a6d5355db7c8e9e3e/01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md) gives the affine monodromy clock, including period 32 in the first 100,001 left-rim sites and a packed replay at time 2,000,000. Here we measure the earliest onset rather than re-proving the clock. The number is **133,258**.

## Local law for the onset front

Let x_j(t)=u_t(-t+j), with x_j=0 for j<0. Put y(t)=x(t+P), d=x xor y, and J_P(t)=min{j≥0:d_j(t)=1}, or infinity for identical rows. Everything also holds in a prefix of width W, reporting infinity as W.

The closed triangular rule is x'_j=x_(j−2) xor (x_(j−1) or x_j). Every matching prefix stays matching. At a finite first discrepancy j, both earlier inputs agree, so its next discrepancy at the same site is exactly 1−x_(j−1)(t). Thus:

* J_P is nondecreasing.
* J_P(t+1)>J_P(t) iff the agreed preceding bit x_(j−1)(t) is 1.
* A jump may skip several addresses; its length is not determined by that one bit.

Equivalently, once a prefix of length W matches at lag P, it has returned forever at that lag. Minimizing over t is a first-passage problem, not a test on late frequencies. For a fixed P that is a multiple of the eventual least prefix period, the first hitting time of W is exactly the least onset of that eventual cycle. A repeat at t and a nonrepeat at t−1 suffice as the onset certificate; test P/2 at the repeat state to verify minimal period when P is dyadic.

| Left prefix length W | Least eventual period P | Exact first repeat time | Strict jumps before the repeat | Largest visible jump |
|---:|---:|---:|---:|---:|
| 4,001 | 16 | 5,293 | 2,128 | 10 |
| 32,769 | 16 | 43,977 | 17,895 | 12 |
| 100,001 | 32 | 133,258 | 54,588 | 12 |

Capture only checks that named prefix. The last case agrees first on 99,999 sites at time 133,252 and stays there until its final jump. In particular, phase recovery at a fixed depth and following the moving diagonal j=t are different questions. The observed ratio near 4/3 in these samples is not a limiting law. The [early dyadic packet](https://github.com/eliottcassidy2000/math/blob/face65c72845094add3e95f3cf2c2433f49dbf15/research/rule30-run-end-early-slab-fixed-time-dyadic-rim-packet.md) uses both rims; the table bounds only the left side and says nothing about cancellation by later sources.

## Exact replay (JavaScript)

```js
function wall(W,P,cap){
 const mask=(1n<<BigInt(W))-1n,step=x=>((x<<2n)^((x<<1n)|x))&mask;
 let a=1n,b=1n,t=0;for(let k=0;k<P;k++)b=step(b);
 const breaks=[]; let adv=0, jump=0;
 let best=0;
 for(;t<=cap;t++){
   const d=a^b, k=d===0n?W:(d&-d).toString(2).length-1;
   if(k>best){breaks.push([t,k]);best=k;}
   if(k===W)break;
   const an=step(a),bn=step(b),dn=an^bn;
   const kn=dn===0n?W:(dn&-dn).toString(2).length-1;
   const gate=k>0&&((a>>BigInt(k-1))&1n)===1n;
   if((kn>k)!==gate||kn<k)throw Error(`gate ${t}`);
   if(kn>k){adv++;jump=Math.max(jump,kn-k);}
   a=an;b=bn;
 }
 if(t>cap)throw Error("bound not reached");
 const next=step(a);
 return {W,P,t,halfPeriodFails:a!==(()=>{let z=a;for(let j=0;j<P/2;j++)z=step(z);return z})(),count:breaks.length,adv,jump,samples:breaks.slice(-6),next:next!==a};
}
const out=[[4001,16,12000],[32769,16,100000],[100001,32,400000]].map(x=>wall(...x));
const expect=[[5293,2128,10],[43977,17895,12],[133258,54588,12]];
if(out.some((x,i)=>!x.halfPeriodFails||String([x.t,x.adv,x.jump])!==String(expect[i])))throw Error("table");
console.log(out);
```
