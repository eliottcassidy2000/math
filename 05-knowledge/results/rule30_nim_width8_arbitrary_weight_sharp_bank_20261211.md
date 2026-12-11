# Six arbitrary Nim weights are sharp at cyclic Rule 30 width eight

The original width-eight row weights 1,…,8 leave four old/new joint Walsh modes. Reweighting the physical rows fixes this completely: with six independent uniformly random cyclic 8-bit rows, the nonzero Nim weights **1,20,25,29,34,83** make the old and once-updated scalar Nim values independent uniform bytes. **No choice of five weights from the full Nim field works.** This is the arbitrary-weight counterpart of the seminar’s [width-16 independence](./hadamard_rule30_nim_width16_exact_independence_20261211.md); at width 16 the seven-row minimum established so far uses the restriction to the original sixteen weights.

Each of the 65,536 output pairs occurs exactly 2³² times on the six-row board. This concerns independent uniform rows and a single horizontal cyclic Rule 30 pass. It is not a statement about a second vertical pass, actual trajectory mixing, or a tournament isomorphism class.

## Exact finite certificate

Let F(a,b) be the unnormalized one-row Walsh coefficient ∑_x(−1)^(a·x+b·R(x)), using raw binary dot products and the cyclic Rule 30 map R. For multiplication by weight w, put T_w=B_wᵀ on raw masks. The joint coefficient of the six-row read is the product of the six F(T_w a,T_w b), divided by the total row count 2⁴⁸. Therefore joint uniformity is equivalent to every nonzero pair being killed by at least one chosen weight. Modes with b=0 and a≠0 vanish for any nonzero weight, so only b≠0 needs enumerating.

Common Nim scaling of the weights just relabels both scalar outputs by an invertible map. It suffices to consider banks containing weight 1. Zero weights do nothing, and repeats do not change whether a Walsh mode survives. Any successful bank with at most five distinct nonzero weights could thus be scaled and padded with fresh weights to produce a five-element bank containing 1.

The replay first applies the exact integer Walsh butterfly at each b to obtain 17,280 nonconstant candidate modes that survive weight 1. For every mode e, store C_e, the 256-bit set of weights that retain it. In a four-element prefix {1,i,j,k}, take the union of C_e over the modes that survive the prefix. A fifth weight d>k works exactly when it is **absent** from that union. The numeric order i<j<k<d lists all binom(254,4)=169,362,501 normalized candidates. In the exhaustive test every candidate has a witness; all nonconstant modes vanish for the displayed six weights. The bitset reordering in the replay tries modes covering many weights first but does not discard any of them. Common scaling is used only to normalize, not to assert there are that many scaling orbits.

As a normalization check, the original 1 through 8 weights have raw masks (ff,55), (ad,6b), (da,b6), (99,bb) with normalized coefficients respectively 2^−25, −2^−23, −2^−23, 2^−26. Both proof and replay use the Nim multiplication tower, not ordinary integer multiplication or an arbitrary isomorphic basis.

## Exact replay

```js
const out=(function(){

function nim(a,b,n=8){if(n===1)return a&b;let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h;
let bd=nim(B,D,h);return (nim(A,C,h)^nim(1<<(h-1),bd,h))|((nim(A,D,h)^nim(B,C,h)^bd)<<h);}
const N=256, by=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>nim(i,j)));
const parity=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const R=x=>(((x<<1)|(x>>7))&255)^(x|((x>>1)|((x&1)<<7)));
const bad=Array.from({length:N},(_,b)=>{let v=Int16Array.from({length:N},(_,x)=>parity(b&R(x))?-1:1);
 for(let j=1;j<N;j*=2)for(let i=0;i<N;i+=2*j)for(let k=i;k<i+j;k++){let x=v[k],y=v[k+j];v[k]=x+y;v[k+j]=x-y;}
 return v;});
const pairs=[];for(let b=1;b<N;b++)for(let a=0;a<N;a++)if(bad[b][a])pairs.push([a,b]);
const trans=by.map(v=>Array.from({length:N},(_,x)=>{let t=0;for(let k=0;k<8;k++)t|=parity(x&v[1<<k])<<k;return t;}));
const masks=trans.map(t=>{let a=new Uint32Array(Math.ceil(pairs.length/32));pairs.forEach(([x,y],i)=>{if(bad[t[y]][t[x]])a[i>>5]|=1<<(i&31);});return a;});
const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0F0F0F0F)*0x1010101)>>>24);};
const ct=(a,b)=>{let n=0;for(let i=0;i<a.length;i++)n+=pop(a[i]&b[i]);return n;};
const intersect=(a,b)=>Uint32Array.from(a,(x,i)=>x&b[i]);

const cover=Array.from({length:pairs.length},()=>new Uint32Array(8));
for(let w=2;w<N;w++){let k=w>>5,bit=1<<(w&31);
 for(let j=0;j<cover.length;j++)if(masks[w][j>>5]&(1<<(j&31)))cover[j][k]|=bit;
}
const cts=cover.map(a=>a.reduce((s,x)=>s+pop(x),0)), order=Array.from({length:pairs.length},(_,i)=>i).sort((i,j)=>cts[j]-cts[i]);
const newMasks=masks.map(m=>{let a=new Uint32Array(m.length);order.forEach((v,i)=>{if(m[v>>5]&(1<<(v&31)))a[i>>5]|=1<<(i&31);});return a;});
const cov=order.map(i=>cover[i]);
let count=0, first=null;
for(let i=2;i<253;i++)for(let j=i+1;j<254;j++){
 const good=[];for(let w=0;w<newMasks[1].length;w++){let x=newMasks[i][w]&newMasks[j][w];if(x)good.push([w,x]);}
 for(let k=j+1;k<255;k++){
  const off=k>>5,start=(k&31)===31?0:(-1<<((k&31)+1))>>>0;
  const seen=new Uint32Array(8);let remain=255-k, X=newMasks[k];
  for(const [r,z] of good){let x=X[r]&z;while(x&&remain){const b=x&-x,m=cov[32*r+31-Math.clz32(b)];x^=b;
   for(let w=off;w<8;w++){const v=m[w]&(w===off?start:-1)&~seen[w];if(v){seen[w]|=v;remain-=pop(v);}}
  }if(!remain)break;}
  if(remain){count+=remain;if(!first){let d=k+1;while(seen[d>>5]&(1<<(d&31)))d++;first=[1,i,j,k,d];}}
 }
}
const bank=[1,20,25,29,34,83];
const survive=ws=>pairs.filter(([a,b])=>ws.every(w=>bad[trans[w][b]][trans[w][a]]));
const initial=[1,2,3,4,5,6,7,8], original=survive(initial).map(([a,b])=>[a.toString(16),b.toString(16),initial.reduce((v,w)=>v*BigInt(bad[trans[w][b]][trans[w][a]]),1n).toString()]);
return {count,first,identity:pairs.length,bank,sixSurvivors:survive(bank).length,original};
})();
if(out.count!==0||out.identity!==17280||out.sixSurvivors!==0||
   JSON.stringify(out.original)!==JSON.stringify([
      ["ff","55","549755813888"],["ad","6b","-2199023255552"],
      ["da","b6","-2199023255552"],["99","bb","274877906944"]
   ]))throw Error("verification failed");
console.log(out);
```
