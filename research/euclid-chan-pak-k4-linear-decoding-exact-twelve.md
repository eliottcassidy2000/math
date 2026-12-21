# Exactly twelve fixed probes for linear K4 decoding

In the sparse strong K4 bank of 193 physical probes, **twelve** are necessary and sufficient to recover all six arc bits by one fixed linear decoder (known bit offsets allowed). [Lagrange's lower bound](lagrange-chan-pak-k4-affine-contrast-budget.md) was eleven, and sixteen sufficed when requiring every individual arc to use a shortest contrast. [Seven physical probes suffice with a nonlinear decoder](littlewood-chan-pak-k4-fixed-seven-adaptive-six.md).

## Attaining panel

Use the twelve masks 1032, 1224, 3200, 80, 520, 640, 272, 513, 130, 643, 1035, 83. In lexicographic arc order, the following array gives the known offset and masks to XOR. The fourth arc uses eight terms: insisting on locally shortest rows would miss this shared solution.
```js
[[0,[1032,3200,272,513,130]],[0,[1032,3200,520,513,83]],[0,[1224,3200,80,513,130]],[0,[1032,3200,80,640,272,513,130,1035]],[1,[1032,1224,3200,513,130,643]],[0,[3200,520,640,513]]]
```

## Excluding eleven

Normalize response columns by subtracting their value on core zero. The projection deleting all linear terms has ambient rank 21, and Lagrange already excluded projection spans of dimension at most four. A winning 11-panel must therefore have projection dimension 5. Each of its eleven nonzero projected columns (counting multiplicities) belongs to 15 of the 31 hyperplanes; some hyperplane contains at least six. If those six project to a space of dimension below four, enlarge their span to dimension four using other bank columns from the proposed five-space. Thus we only need to enumerate four-spaces spanned by bank directions with capacity at least six, then add one available direction.

There are **72,581** such four-spaces, found from **174,162** generating four-tuples with capacity at least six. Extending by one direction gives only **16** distinct five-spaces of capacity at least eleven. None has full column rank eleven when the six linear coordinates are restored. The maximum capacity is twelve; capacity alone is not enough.

## Replay

Prepend [Euler's generator](euler-k4-strong-border-six-adaptive-reads.md#replay) defining A. The code packs the nonlinear coordinates by elimination, and counts distinct normalized response classes in each projection.

```js
const full=(1n<<64n)-1n;
const NORM=x=>x&1n?x^full:x;
const B=[...new Map([...A].map(([q,b])=>[NORM(b),q]))].filter(([b])=>b);
const sh=Array.from({length:6},(_,j)=>Array.from({length:64},(_,i)=>i).reduce((v,i)=>i>>j&1?v:v|1n<<BigInt(i),0n));
const G=new Map(), basis=[], keys=[];
for(const [b,q] of B){
 let a=b,l=0,w=0;
 for(let i=0;i<6;i++)a^=(a&sh[i])<<BigInt(1<<i);
 for(let i=0;i<6;i++)if(a>>BigInt(1<<i)&1n){l|=1<<i;a^=1n<<BigInt(1<<i);}
 for(let j=0;j<basis.length;j++){const [v,h]=basis[j];if(a>>h&1n){a^=v;w^=1<<j;}}
 if(a){w^=1<<basis.length;basis.push([a,BigInt(a.toString(2).length-1)]);}
 if(!w)throw Error('zero nonlinear image');
 if(!G.has(w)){G.set(w,[]);keys.push(w);}G.get(w).push((w<<6)|l);
}
const N=keys.length, D=new Uint8Array(1<<basis.length);
for(const [w,rows] of G)D[w]=rows.length;
const P=new Int32Array(4),Q4=new Int32Array(8),S4=new Int32Array(16);
function rank(rows){
 const p=new Int32Array(32);let n=0;
 for(let x of rows)while(x){let b=31-Math.clz32(x);if(p[b])x^=p[b];else{p[b]=x;n++;break;}}
 return n;
}
const flats=new Map();let count=0;
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 const x=keys[i],y=keys[j];P[1]=x;P[2]=y;P[3]=x^y;
 for(let k=j+1;k<N;k++){const z=keys[k];if(z===P[3])continue;
  let s=0;for(let u=0;u<4;u++){Q4[u]=P[u];Q4[u+4]=P[u]^z;s+=D[Q4[u]]+D[Q4[u+4]];}
  for(let l=k+1;l<N;l++){let w=keys[l],t=0,bad=false;
   for(let u=0;u<8;u++){const v=Q4[u]^w;if(!v){bad=true;break;}t+=D[v];}
   if(bad||s+t<6)continue;count++;
   for(let u=0;u<8;u++){S4[u]=Q4[u];S4[u+8]=Q4[u]^w;}
   const F=[...S4].sort((a,b)=>a-b), key=F.join();
   if(!flats.has(key))flats.set(key,[F,s+t]);
  }
 }
}
const seen=new Set();let max=0;
for(const [F,s] of flats.values())for(const w of keys){
 const V=F.map(v=>v^w);if(V.includes(0))continue;
 let t=0;for(const v of V)t+=D[v];max=Math.max(max,s+t);if(s+t<11)continue;
 const U=F.concat(V).sort((a,b)=>a-b),key=U.join();if(seen.has(key))continue;seen.add(key);
 if(rank(U.flatMap(x=>G.get(x)??[]))===11)throw Error('eleven works');
}
if(basis.length!==21||count!==174162||flats.size!==72581||seen.size!==16||max!==12)throw Error('census');
for(const [j,[off,masks]] of [[0,[1032,3200,272,513,130]],[0,[1032,3200,520,513,83]],[0,[1224,3200,80,513,130]],[0,[1032,3200,80,640,272,513,130,1035]],[1,[1032,1224,3200,513,130,643]],[0,[3200,520,640,513]]].entries()){
 const u=masks.reduce((s,q)=>s^A.get(q),off?full:0n);
 for(let x=0;x<64;x++)if(Number(u>>BigInt(x)&1n)!==(x>>j&1))throw Error('decoder');
}
```
