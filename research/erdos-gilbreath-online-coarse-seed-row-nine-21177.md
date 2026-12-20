# No offline bank: certify the row-110 seed by online row-nine reads

On the first 262,144 prime half-gaps beginning at 3 and ending at 3,681,151, start with a uniform coarse alphabet: {1} and {2} are singletons; for x≥3 use blocks of four split by parity, {3,5}, {4,6}, {7,9}, {8,10}, and so on. There are 49,779 singleton sites. A deterministic online policy makes **191,188 exact queries and leaves 21,177 genuinely two-choice gaps unread**, even during selection. All 2^21,177 independent completions give the same entire row nine, the required cap-two seed with an odd binary lane at row 110, the leading wall through row 128, and a binary row as early as 112.

This answers the acquisition question raised by [Hardy's online neighbor query](https://github.com/eliottcassidy2000/math/blob/66ec1d69bfdbfcb0f8b4dac7440da6c39e5a52a2/research/hardy-gilbreath-row110-online-gap-query-policy.md) with a different policy. This is not fewer reads than the strongest offline masks, which know the reference before choosing what to omit. The first read phase is uniform; the verifier has no mask and can see exact values only through its query callback.

## The local test

Read the nonsingleton sites in the first nine inputs to protect the early wall. Then move left to right through the row-nine outputs. Each has a ten-cell raw cone. Compute its apex on all currently admitted assignments. A constant output needs no query. Otherwise, choose the raw coordinate whose two branches have the smallest worst number of distinct apex values, breaking ties by the smaller total number, then the rightmost index. Query that coordinate and repeat. Shrinking later palettes cannot undo a verified cell, so the finished row is the exact row on the entire remaining product. The cap, lane, early wall, and binary endpoint are then checked on this common sequence. At most ten sites are in a local cone; even the full local truth table is small.

There is no distribution-free guarantee of erasing this many: for an all-{3,5} coarse record with all replies equal to 3 and N≥2d+1, every site must be queried to certify an exact row d. Otherwise flipping that one unread site to 5 changes the output of a cone where it is an endpoint. The savings are from the actual prime tape, not raw entropy alone. This is a certificate for a finite prefix, not an arithmetic source of indefinitely recurring seeds.

```js
const N=262144,L=4000000,F=new Uint8Array(L+1),p=[];
for(let i=2;i<=L&&p.length<N+2;i++)if(!F[i]){
 p.push(i);for(let j=i*i;j<=L;j+=i)F[j]=1;
}
const h=Int16Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2);
function online(d,lo,up,read){
 const N=lo.length;
 const reveal=j=>{const x=read(j);if(x!==lo[j]&&x!==up[j])throw Error("incompatible observation");lo[j]=up[j]=x;};
 let fixed=0,reads=0;for(let i=0;i<N;i++)fixed+=+(lo[i]===up[i]);
 for(let i=0;i<d;i++)if(lo[i]!==up[i]){reveal(i);reads++;}
 const ans=new Int16Array(N-d),v=new Int16Array(d+1);
 function apex(){for(let t=d;t;t--)for(let j=0;j<t;j++)v[j]=Math.abs(v[j]-v[j+1]);return v[0];}
 for(let i=0;i<N-d;i++)for(;;){
  let cand=[];for(let j=0;j<=d;j++)if(lo[i+j]!==up[i+j])cand.push(j);
  let m=1<<cand.length, all=new Int16Array(m);
  for(let k=0;k<m;k++){for(let j=0;j<=d;j++)v[j]=lo[i+j];for(let z=0;z<cand.length;z++)if(k&(1<<z))v[cand[z]]=up[i+cand[z]];all[k]=apex();}
  if(all.every(x=>x===all[0])){ans[i]=all[0];break;}
  let pick=0, best=Infinity;
  for(let j=0;j<cand.length;j++){
   let q=[new Set,new Set];for(let k=0;k<m;k++)q[(k>>j)&1].add(all[k]);
   let score=Math.max(q[0].size,q[1].size)*100+q[0].size+q[1].size;
   if(score<=best){best=score;pick=j;}
  }
  const j=i+cand[pick];reveal(j);reads++;
 }
 let a=lo.slice(0,d);
 while(a.length){if(a[0]>1)throw Error("early wall");a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 a=ans;
 for(let t=d;t<=128;t++){
  if(a[0]>1)throw Error("wall");
  if(t===110&&a.some((x,i)=>x>((i&1)?1:2)))throw Error("seed");
  if(t===112&&a.some(x=>x>1))throw Error("row 112");
  if(t<128)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
 return {d,fixed,reads,unread:N-reads-fixed};
}
const lo=h.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1));
const up=h.map((x,i)=>x<3?x:lo[i]+2);
const result=online(9,lo,up,j=>h[j]);
if(result.unread!==21177||result.reads!==191188||result.fixed!==49779||p.at(-1)!==3681151)throw Error(JSON.stringify(result));

```
