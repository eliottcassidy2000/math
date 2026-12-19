# Rule 126 crossing-column counts: exact stationary law modulo 64

The [parity-conditioned stationary law at precision five](https://github.com/eliottcassidy2000/abstract-structures/blob/4af723d4265c48380d6b2deec7319bed3aca0796/abstract-concepts/rule126-column-residue-stationary-mod32.md) extends to precision six. A column sampled uniformly at panel width 2^m has, as m→∞, probability **1/96** for each even residue mod 64 and **1/48** for each odd residue. The continuation chain has exactly **338,560 states**.

The certificate has common weight denominator
     
    15 · 2^20 · 65535² · 65537 = 4,427,151,022,665,105,408,000.

This is a verified denominator, not a general recurrence. Omitting the initial factor 15 did not give integral weights at this precision. The existing pattern from 16 and 32 alone is therefore not sufficient as a guess.

## Certificate and why it proves a limit

Use the [six suffix signature coordinates](https://github.com/eliottcassidy2000/math/blob/e0a69926a1622aa67f4c785842364d4091a1b420/research/weil-rule126-column-reader-exact-dyadic-precision-staircase.md). The entries in a signature are evaluations on (empty,1,0,00,10,010). The two integer matrices Q below are the expressed suffix transitions in that basis: their rows are the coordinates of the corresponding prepended suffix in the same column lattice. Consequently the first signature entry is the output and closure under the two transitions generates precisely the reachable continuation classes modulo 64.

Uniform random column bits choose the two outgoing arcs with probability 1/2. The reverse graph reaches all 338,560 states from the initial state, and a self-loop occurs, so the reachable chain is irreducible and aperiodic. To find a certificate without storing huge integers at every iterative step, split each numerical mass into high and low binary limbs, and truncate the low limb after each transfer. This procedure proposes a vector only. The subsequent BigInt checks verify positivity, normalization, all 338,560 stationary equations, and all 64 residue totals exactly. The totals are 46,116,156,486,094,848,000 for each even residue and twice that for each odd residue. Ergo this is a finite Markov convergence proof, not an extrapolation from finite panels.

```js
const Q=[[[0,0,1,0,0,0],[-1,1,2,0,0,0],[0,0,0,1,0,0],[0,0,0,1,0,0],[0,0,0,0,0,1],[0,0,-2,5,0,1]],[[0,1,0,0,0,0],[-1,2,0,0,0,0],[0,0,0,0,1,0],[-2,0,0,0,1,0],[-3,3,0,0,1,0],[-7,1,0,-2,6,0]]],start=[1,2,1,1,4,7]; 
function graph(q,max){
 const m=q-1, keys=new Float64Array(max), maps=[new Int32Array(max),new Int32Array(max)], out=new Uint8Array(max);
 const key=v=>v.reduceRight((a,b)=>a*q+b,0), ids=new Map(); keys[0]=key(start);ids.set(keys[0],0);
 const a=new Int32Array(6);let n=1;
 for(let i=0;i<n;i++){
  let s=keys[i];for(let j=0;j<6;j++){a[j]=s&m;s=Math.floor(s/q);}out[i]=a[0];
  for(let b=0;b<2;b++){
   let k=0;for(let j=5;j>=0;j--){let v=0;for(let x=0;x<6;x++)v+=Q[b][j][x]*a[x];k=k*q+(v&m);}
   let idx=ids.get(k);if(idx===undefined){if(n===max)throw Error("overflow");idx=n++;keys[idx]=k;ids.set(k,idx);}maps[b][i]=idx;
  }
 }
 return {n,A:maps[0].subarray(0,n),B:maps[1].subarray(0,n),out:out.subarray(0,n)};
}
const den=2n**20n*65535n**2n*65537n*15n;
const {n,A,B,out}=graph(64,350000), Qbase=2**24, S=2**24;
let hi=new Float64Array(n),lo=new Float64Array(n),H=new Float64Array(n),L=new Float64Array(n);
hi[0]=Number(den/BigInt(Qbase));lo[0]=Number(den%BigInt(Qbase));
for(let t=0;t<270;t++){
H.fill(0);L.fill(0);
for(let i=0;i<n;i++){const a=A[i],b=B[i];H[a]+=hi[i];H[b]+=hi[i];L[a]+=lo[i];L[b]+=lo[i];}
for(let i=0;i<n;i++){const y=(L[i]+(H[i]&1)*Qbase)/2, c=Math.floor(y/Qbase);hi[i]=Math.floor(H[i]/2)+c;lo[i]=Math.floor((y-c*Qbase)*S)/S;}
}
const w=Array.from(hi,(a,i)=>BigInt(a)*BigInt(Qbase)+BigInt(Math.round(lo[i])));
const v=Array(n).fill(0n),hist=Array(64).fill(0n);
for(let i=0;i<n;i++){v[A[i]]+=w[i];v[B[i]]+=w[i];hist[out[i]]+=w[i];}
const head=new Int32Array(n).fill(-1),next=new Int32Array(2*n);
let loop=false;for(let i=0;i<n;i++){for(let b=0;b<2;b++){const j=(b?B:A)[i],e=2*i+b;next[e]=head[j];head[j]=e;if(i===j)loop=true;}}
const seen=new Uint8Array(n),vis=[0];seen[0]=1;
for(let x of vis)for(let e=head[x];e!==-1;e=next[e]){const j=e>>1;if(!seen[j]){seen[j]=1;vis.push(j);}}
if(n!==338560||vis.length!==n||!loop)throw Error("ergodicity");
if(w.some((x,i)=>x<=0n||2n*x!==v[i])||w.reduce((s,x)=>s+x,0n)!==den)throw Error("stationary certificate");
if(hist.some((x,i)=>x*96n!==BigInt(i%2?2:1)*den))throw Error("residue total");
console.log({states:n,den,even:hist[0],odd:hist[1]});
```

This concerns the fixed public Rule 126 singleton orbit only. It leaves the all-precision stationary law open.
