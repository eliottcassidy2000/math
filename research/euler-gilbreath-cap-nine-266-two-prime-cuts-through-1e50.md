# Two-prime cuts rule out 266-gap odd cap-nine runs through 10^50

The [earlier 10^46 audit](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/research/euler-gilbreath-cap-nine-266-excluded-through-1e46.md) used only compulsory vertices. Keeping the optional-path cuts extends the actual exclusion to **10^50**, hence at most 265 gaps there. It does not change the sharp admissible ceiling 266 or imply a 265-gap occurrence.

Each phase's 224 compulsory vertices split the exact optimal-path DAG into 34 segments with choices: 24 with two paths, eight with three, one with four, and one with eight. The product is 3,522,410,053,632, but the local choices can be tested separately because every path passes the joining vertices. Over both phases the maximum half-span of a segment is 33, so a later prime p≥67 can hit at most one optional vertex in any one segment. A single optional vertex cannot kill the segment. Yet in the phase starting at half-index 7599, residues 59 mod 67 and 58 mod 73 kill a two-site cut at full offsets 678 and 672, respectively. Both residues separately miss every compulsory vertex. Their union kills every path. This is a relational test that neither single-prime test can detect.

The exact cut test leaves 69,350 lanes per phase through 113, rather than 870,912 with compulsory sites alone. Through 127 there are 682,790 lanes per phase. Enumeration up to 10^50 leaves respectively 17,008,551 and 17,007,554 starts, rejected by compulsory-site tests through prime 181. The earlier verified small-start bound already handles starts ≤181, where a divisor might equal the marked prime itself.

## Replay

```js
const rows=[];
function onRow(w){rows.push(w);}

const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}

const R0=[[8,8,6,9,16,16,29,30,27,17,57,41],[12,15,12,12,25,13,20,20,41,51,30,28]];
let O=[];
for(const R of R0){const z=scan(R),B=Array(M).fill(0n),C=Array(M).fill(0n);
for(let i=0;i<M;i++)if(D[i]>=0){if(D[i]===0)B[i]=1n;else for(const g of G)if(i>=g&&D[i-g]===D[i]-1)B[i]+=B[i-g];}
for(let i=M-1;i>=0;i--)if(D[i]>=0){if(D[i]===z.max)C[i]=1n;else for(const g of G)if(i+g<M&&D[i+g]===D[i]+1)C[i]+=C[i+g];}
let tot=0n;for(let i=0;i<M;i++)if(D[i]===z.max)tot+=B[i];
const core=[],union=[],S=[],E=[];for(let i=0;i<M;i++)if(B[i]*C[i]>0n){union.push(i+cut);if(D[i]===0)S.push(i+cut);if(D[i]===z.max)E.push(i+cut);if(B[i]*C[i]===tot)core.push(i+cut);}
O.push({R,total:tot.toString(),S,E,core,union});
}
const Q0=[67,71,73,79,83,89,97,101,103,107,109,113,127],P0=[131,137,139,149,151,157,163,167,173,179,181], B0=[2,3,5,7,11,13,...Q.slice(0,12)];
const mod=(x,p)=>(x%p+p)%p, inv=(x,p)=>{for(let z=1;z<p;z++)if(x*z%p===1)return z;throw Error("inverse");};
const H=10n**50n,out=[];
for(const f of O){
 scan(f.R);const start=f.S[0],U=new Set(f.union),V=f.union.filter(x=>!f.core.includes(x)), bits=new Map(V.map((x,i)=>[x,1n<<BigInt(i)]));
 const seg=[];
 for(let i=1;i<f.core.length;i++){const l=f.core[i-1],r=f.core[i],P=[];
 function dfs(x,w){if(x===r){P.push(w);return;}for(const g of G){const y=x+g;if(y<=r&&U.has(y)&&D[y-cut]===D[x-cut]+1)dfs(y,w|(bits.get(y)??0n));}}
 dfs(l,0n);if(P.length>1)seg.push(P);}
 const pcounts=seg.map(x=>x.length).sort((a,b)=>a-b).join(",");if(pcounts!==[...Array(24).fill(2),...Array(8).fill(3),4,8].join(","))throw Error("segments");
 const safe=w=>seg.every(P=>P.some(z=>(w&z)===0n));
 const c=f.core.map(x=>2*(x-start)), nm=(p,r)=>V.reduce((w,x,i)=>(2*(x-start)+r)%p===0?w|(1n<<BigInt(i)):w,0n);
 if(start===7599){const u=nm(67,59),v=nm(73,58);if(!c.every(x=>(x+59)%67&&(x+58)%73)||!safe(u)||!safe(v)||safe(u|v))throw Error("two-prime cut");}
 let b=0n,m=1n;
 for(let i=0;i<B0.length;i++){const p=B0[i],pp=BigInt(p),r=p===2?1:i<=5?mod(2*start+1,p):mod(2*(start-f.R[i-6]),p);
 b+=m*BigInt(mod((r-Number(b%pp))*inv(Number(m%pp),p),p));m*=pp;}
 let a=[[b,0n]],L113=0;
 for(const p of Q0){const pp=BigInt(p),v=inv(Number(m%pp),p),R=Array.from({length:p},(_,i)=>i).filter(i=>c.every(x=>(x+i)%p)).map(r=>[r,nm(p,r)]),z=[];
 for(const [x,w] of a){const r0=Number(x%pp);for(const [r,l] of R){const u=w|l;if(safe(u))z.push([x+m*BigInt(mod((r-r0)*v,p)),u]);}}
 a=z;m*=pp;if(p===113)L113=a.length;
 }
 const guards=P0.map(p=>{const B=new Uint8Array(p).fill(1);for(const o of c)B[mod(-o,p)]=0;return [BigInt(p),B];});
 const hist=Array(P0.length+1).fill(0);
 for(const [b] of a)for(let x=b;x<=H;x+=m){hist[0]++;for(let i=0;i<guards.length;i++){const [p,h]=guards[i];if(!h[Number(x%p)])break;hist[i+1]++;}}
 out.push({start,L113,L127:a.length,m:String(m),hist});console.log(out.at(-1));
}
if(out.some(z=>z.L113!==69350||z.L127!==682790||z.hist.at(-1)!==0)||out[0].hist[0]!==17008551||out[1].hist[0]!==17007554)throw Error("final audit");

```
