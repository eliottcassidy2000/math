# Six-bit residue payment needs exactly the first fifteen high-bit depths

Retain the exact demand in [Riemann's 151-entry million-append census](https://github.com/eliottcassidy2000/math/blob/b2e0fc224f853e969c9e07366bccea498d104802/research/riemann-gilbreath-million-residue-payment-census.md). For every depth read the low six bits; at a fixed, edge-independent set of named depths also allow the Boolean comparison height≥64. In this model the **unique smallest sufficient bank is depths 0 through 14**, of size 15. Depth zero is the newest half-gap. No high-bit comparisons at any of the remaining 136 depths are necessary. This certifies the payment only and keeps the demand and binary-horizon inputs of the source.

At the 92 edges where low bits fall short, no true high bit lies beyond depth 14. The following forcing edges demand every high bit they actually have, so every listed depth is individually mandatory. Each mark supplies 64 units (all tested values are at most 77).
```
edge ending at    required high depths
2,010,881         0,1,2,3
4,652,623         10
4,652,677         11
4,652,689         12
4,652,699         13
4,652,719         14
11,114,123        4,5,6,7
11,114,203        8,9
```
The five edges at 4.65 million show why the two five-mark bottlenecks at newest depths do not by themselves determine a globally sufficient set. This does not constrain other encodings or a Boolean predicate mixing several heights.

## Replay
```js
const N=2**24,Q=2**20,H=146,R=151,z=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!z[i])for(let j=i*i;j<=N;j+=i)z[j]=1;
for(let i=3;i<=N&&P.length<=Q+1;i+=2)if(!z[i])P.push(i);
if(P.length!==Q+2)throw Error("short prime prefix");
const E=new Uint8Array(R), required=new Map([[2010881,[0,1,2,3]],[4652623,[10]],[4652677,[11]],[4652689,[12]],[4652699,[13]],[4652719,[14]],[11114123,[4,5,6,7]],[11114203,[8,9]]]);
let misses=0,high=0;
for(let j=0;j<Q;j++){
 let x=(P[j+1]-P[j])/2,b=(P[j+2]-P[j+1])/2-1,m=0,pay=0,bits=[];
 for(let i=0;i<Math.min(R,j+1);i++){
  const old=E[i];E[i]=x;high=Math.max(high,x);pay+=x&63;
  if(x>=64)bits.push(i);
  if(i<H){if(x>1)b=Math.max(b,m+2*x-1);m+=x;}else if(x>1)throw Error("binary horizon");
  x=Math.abs(x-old);
 }
 if(pay<b){
  misses++;const q=Math.ceil((b-pay)/64);
  if(bits.some(i=>i>=15)||bits.length<q)throw Error("fixed bank fails");
  const s=required.get(P[j+1]);if(s){if(q!==bits.length||String(s)!==String(bits))throw Error("forcing edge");required.delete(P[j+1]);}
 }
}
if(high!==77||misses!==92||required.size)throw Error("census");
```
