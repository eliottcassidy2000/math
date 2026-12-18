# The last receipt synchronizes by append 68

The [four-carry audit](https://github.com/eliottcassidy2000/math/blob/33674d8c8942a31429ad9945523e55ad8fce1cb6/research/littlewood-gilbreath-last-receipt-reset-four-carry-strips.md) gave a certified upper bound of 76 appends on the full reset at the remaining anchor 1,965,289. With the same constraints and actual gap continuation, **five adjacent carries certify a reset by append 68, at prime 1,966,301**. The exact time is now in [51,68], using the previously verified distinct lift at append 50. This asserts neither that 68 is optimal nor that the alternative lifts are literal earlier prime histories.

I keep the same pointwise domains dictated by the exact incoming parity and last-height crossings. For a strip of five current carries, its next five carries depend only on those five values and the preceding carry. Join with the immediately preceding strip on four shared entries. At the first strip use the allowed old height at this depth instead. These local joins give a sound superset at each position by induction. The actual odd-prime input and old edge are rebuilt by sieve and recursion. I pack each five-carry tuple into **30 exact bits** (no height can exceed the largest input; the actual bound is below 64). This changes representation only, not the permitted joins.

For the 70-append horizon the maximum strip has **82,589** tuples. By depth **142**, all strip values are binary and the fixed incoming tail is binary; parity therefore certifies the omitted suffix. Among the recorded coordinate projections, the first append that was singleton at every depth is 68. A 76-append horizon produces the same result; a 60-append horizon at width five certifies no synchronization. The latter is an inconclusive relaxation, not an improved lower bound.

The result still needs the actual supplied future gaps and the old parity/skyline constraints. It does not make those constraints an autonomous state or prove Gilbreath.

## Replay through the 70-append horizon

```js
function packed(old,g,w){
 const k=g.length, L=[];
 old.forEach((h,j)=>{for(let u=2;u<=h;u++)L[u]=j;});
 const D=old.map((x,j)=>j>(L[2]??-1)?[x]:Array.from({length:1+Math.max(...L.flatMap((k,h)=>k>=j?[h]:[]))},(_,y)=>y).filter(y=>(x-y)%2===0&&L.every((k,h)=>(j!==k||y>=h)&&(k>=j||y<h))));
const sh=6,mask=63, high=(1<<(sh*(w-1)))-1;
let V=Array.from({length:k-w+1},(_,j)=>new Set([g.slice(j,j+w).reduce((a,v,i)=>a|(v<<(sh*i)),0)]));
const ever=new Uint8Array(k);let peak=1;
for(let d=0;d<old.length;d++){
 let cold=d>(L[2]??-1);
 for(let j=0;j<V.length;j++){
  const r=V[j].values().next().value;
  for(const z of V[j]){
   for(let t=0;t<w;t++){const x=(z>>>(sh*t))&mask;if(x>1)cold=false;if(x!==((r>>>(sh*t))&mask))ever[j+t]=1;}
  }
 }
 if(cold)return {d,peak,sync:ever.indexOf(0)+1};
 const W=[];
 for(let j=0;j<V.length;j++){
  const U=new Set(),M=new Map;
  if(j)for(const z of V[j-1]){const k=z>>>sh,a=M.get(k);if(a)a.push(z&mask);else M.set(k,[z&mask]);}
  for(const z of V[j]){
   const A=j?M.get(z&high):D[d];if(!A)continue;
   let y=z&mask,u=z>>>sh,v=0;
   for(let i=1;i<w;i++,u>>>=sh){const x=u&mask;v|=Math.abs(x-y)<<(sh*i);y=x;}
   for(const x of A)U.add(v|Math.abs(x-(z&mask)));
  }
  if(!U.size)throw Error("empty");if(U.size>300000)return {cap:U.size,d};
  W.push(U);peak=Math.max(peak,U.size);
 }
 V=W;
}
}
const p=[], F=new Uint8Array(1966400);
for(let n=2;n<F.length;n++)if(!F[n]){
 if(n>2)p.push(n);if(n*n<F.length)for(let j=n*n;j<F.length;j+=n)F[j]=1;
}
const I=p.indexOf(1965289);let a=new Uint8Array(256),b=new Uint8Array(256);
for(let i=1;i<=I;i++){
 b[0]=(p[i]-p[i-1])/2;
 for(let j=1;j<Math.min(i,256);j++)b[j]=Math.abs(b[j-1]-a[j-1]);
 [a,b]=[b,a];
}
const g=p.slice(I+1,I+71).map((x,j)=>(x-p[I+j])/2);
if(a.some(x=>x>=64)||g.some(x=>x>=64))throw Error("packing range");
const r=packed(Array.from(a),g,5);
if(r.d!==142||r.peak!==82589||r.sync!==68||p[I+68]!==1966301)throw Error(JSON.stringify(r));

```
