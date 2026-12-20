# All-stage shared parity buys 247 more binary cells

[Hadamard's cycle](https://github.com/eliottcassidy2000/math/blob/233179776de0594cc60731647b18b61e8676ee5c/research/hadamard-gilbreath-two-append-shared-parity-cycle.md) improves a rooted burst certificate by sharing the history across its final two stages. At small dyadic checkpoints we can share **all** stages and evaluate the exact endpoint of this sufficient live-hit strategy.

Use [Weil's 32,768-gap reset at depth 14,899](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md). Keep its coarse completion promise and append arbitrary positive half-gaps at most 32. The uniform driver charge in this certificate is 57 live hits per appended diagonal, including when earlier actual magnitudes would allow less.

| Unread appends | Independent minima | Couple last two | Couple last three | Couple every stage |
|---:|---:|---:|---:|---:|
| 9 | 16,077 | 16,061 | 16,045 | **15,997** |
| 17 | 17,255 | 17,245 | 17,213 | **17,008** |

These are binary suffix starts, so smaller is better. For 17 appends capped at 64 instead, the independent start is 17,530, the two-stage start 17,519, and the all-stage start **17,211**. All three full sharing worst tables are unique (respectively 161, 7,460 and 37,973 in little-endian bit-mask notation).

## Why the calculation shares an actual history

At a dyadic checkpoint P, every periodic flip table of length P is possible by the triangular Pascal map. At stage j<P its predecessor perturbation is Δ^(P−j)x, where Δ compares consecutive entries with XOR cyclically. In particular Δ^P=0 on a period-P table, so stage zero has no uncertainty. For each one of the 2^P tables x compute the first position at which the requisite number of live drivers has appeared, using the previously computed endpoint on **the same** x as the starting position. After the requisite hits, that diagonal is binary and stays binary by ordinary folds. Maximize the final endpoint only after all stages. The extra append bit after stage P cannot affect the driver count that certifies its own cooling and needs no enumeration.

The parity model includes every allowed magnitude branch and the starting coarse colors already fix their parities. It is safe to use the same bound across those branches. The result is exact for the chosen hit strategy, not for the smallest possible true binary boundary; charging 57 hits can be wasteful. These are synthetic appends of bounded magnitude to a rooted actual prime prefix, not an infinite renewal proof or a fixed-depth moving reset.

## Replay

```js
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}

function integrate(v){const z=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)z[i+1]=z[i]^v[i];return z;}
function first(read,r,R,B){if(read(r,R)<B)return Infinity;let lo=r,hi=R;while(lo<hi){let z=(lo+hi)>>1;if(read(r,z)>=B)hi=z;else lo=z+1;}return lo;}

function scan(C,P,steps){
 let [v,M]=encode(32768),r=14899,B=Math.max(C,M)-1;for(let j=0;j<=P-steps;j++){r=first(reading(v,j),r,v.length,B);v=integrate(v)}
 let R=r,later=[];for(let j=P-steps+1;j<=P;j++){later.push(v);R=first(reading(v,j),R,v.length,B);v=integrate(v)}
 let best=-1,bestX=-1,all=0,dist=[];
 for(let x=0;x<2**P;x++){let phase=[x];for(let i=1;i<steps;i++){let y=phase[0];phase.unshift(y^((y>>1)|((y&1)<<(P-1))))}
 let d=r;for(let j=0;j<steps;j++){let rem=B;let w=later[j];while(d<w.length&&rem) {rem-=w[d]^((phase[j]>>(d%P))&1);d++}if(rem){d=Infinity;break}}
 if(d>best){best=d;bestX=x;all=1}else if(d===best)all++;dist.push(d)}
 return {C,P,steps,B,r,R,best,bestX,all,tails:later.map(x=>x.length)}
}

for(const [C,P,steps,best,bestX] of [[32,8,2,16061,129],[32,8,3,16045,1],[32,8,9,15997,161],[32,16,2,17245,20660],[32,16,3,17213,29252],[32,16,17,17008,7460],[64,16,17,17211,37973]]){
 const q=scan(C,P,steps);
 if(q.best!==best||q.bestX!==bestX||q.all!==1)throw Error(JSON.stringify(q));
 console.log(q);
}
```
