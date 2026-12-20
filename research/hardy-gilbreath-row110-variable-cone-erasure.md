# Row 110 from coarser raw gaps: stop counting a cone once it dies

On [Heraclitus's rooted prefix](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) of 262,144 half-gaps (through 3,681,151), **23,766 large half-gap magnitudes can be replaced by independent two-value bands without changing any cell from row 20 onward**. In particular the whole row 110 is the same, including its odd-index binary lane and even-index cap 2; the leading wall stays safe before row 20 in every completion, and row 128 is entirely binary. The colors are the exact categories 1 and 2 and, for larger values, a four-wide band starting at 3,7,11,… together with parity. The remaining 188,599 large magnitudes are read exactly; the colors already specify the 49,779 small values. This is a finite certificate over 2^23766 independent completions, not an indefinite renewal proof.

[Lagrange's paired-sum certificate](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) separates groups through row 110 while preserving a sum per pair. Here the observations are independent bands and the relevant separation is **through the earlier extinction**, not the target row.

## Variable separation lemma

On a reference tape let candidate i have one allowed alternative, differing only at i. Suppose this single change has died by row tᵢ, meaning its entire row then equals the reference. It lies inside [i−r,i] at row r, after clipping to the finite row. Pick a bank satisfying |i−j|>min(tᵢ,tⱼ) for every pair. At any row r a cell has at most one selected input whose single change could still affect one of its parents: such an input has tᵢ≥r, and two would have separation at most r. Inductively the combined update is therefore either the baseline or the one-input update. At max tᵢ the whole row is the reference for every combination. The wall up to then is also certified if each one-input check keeps its left entry at most 1. Later rows use the common tape. Returning to the original prime gaps, the preceding gap 3−2=1 stays 1 since |1−2a|=1 for a=0 or 1.

We discovered the bank using the true magnitudes (not an acquisition-cost claim): sort successful single changes by increasing extinction, then index, and exclude a radius tᵢ around each admitted site. **The verification below does not read the true magnitudes at any selected site**: choose the lower end of every withheld pair as the single common reference and compare each candidate to its other endpoint. At depth tᵢ only [i−tᵢ,i] can differ. The full row checks run from that canonical completion.

There is also a discovery rule that does not rely on the candidate magnitudes: fix a 16-row test, greedily mark the first nonsingleton site at least 17 positions beyond the last candidate, read the other large magnitudes, test both allowed values at each candidate, and read only the failures. This independently omits **8,149** nonsingleton magnitudes on the same prefix. These are different access claims: 23,766 with a supplied bank, 8,149 with online acquisition using the coarse tape.

## Replay

```js
const N=262144,S=new Uint8Array(4000001),P=[];
for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1}
if(P.length!==N+2)throw Error("sieve");
const g=Uint16Array.from(P.slice(2),(p,i)=>(p-P[i+1])/2);
function runDrop(T){
 const ref=[Int16Array.from(g)];
 for(let t=1;t<=T;t++)ref.push(Int16Array.from({length:N-t},(_,i)=>Math.abs(ref[t-1][i]-ref[t-1][i+1])));
 const a=new Int16Array(T+1),b=new Int16Array(T+1),count=Array(T+1).fill(0);
 const all=[];
 for(let i=0;i<N;i++){
  const x=g[i];if(x<3)continue;
  a[0]=x+(((x-3)&2)?-2:2);
  let p=a,q=b,ok=i!==0,dead=0;
  for(let t=1;t<=T&&ok;t++){
   const lo=Math.max(0,i-t),hi=Math.min(i,N-t-1),before=Math.max(0,i-t+1),oldMax=Math.min(i,N-t);
   let alive=false;
   for(let j=lo;j<=hi;j++){
    const u=j>=before&&j<=oldMax?p[j-before]:ref[t-1][j];
    const v=j+1>=before&&j+1<=oldMax?p[j+1-before]:ref[t-1][j+1];
    const w=Math.abs(u-v);q[j-lo]=w;alive||=w!==ref[t][j];
    if(j===0&&w>1)ok=false;
   }
   if(!alive){dead=t;break}
   let tmp=p;p=q;q=tmp;
  }
  if(ok&&dead){count[dead]++;all.push([i,dead]);}
 }
 return {count,all};
}
const candidates=runDrop(20).all;
const blocked=new Uint8Array(N),bank=[];
for(let t=1;t<=20;t++)for(const [i,d] of candidates)if(d===t&&!blocked[i]){
 bank.push([i,t]);
 for(let j=Math.max(0,i-t);j<=Math.min(N-1,i+t);j++)blocked[j]=1;
}
if(bank.length!==23766)throw Error("bank");
const fromColor=(x)=>x<3?x:x-(((x-3)&2)?2:0);
const deadlines=new Uint8Array(N);for(const [i,t] of bank)deadlines[i]=t;
for(const [i,t] of bank)for(let j=i+1;j<=i+t&&j<N;j++)if(deadlines[j]>=j-i)throw Error("overlap");
const proposed=deadlines;
let read=0,attempt=0,omitted=0;
const take=i=>{read++;return g[i]};
const base=Int16Array.from(g,(x,i)=>x<3?x:proposed[i]?fromColor(x):take(i));
function check(i){ const H=deadlines[i];
 const lo=Math.max(0,i-H),hi=Math.min(N-1,i+H);
 let l=Array.from(base.slice(lo,hi+1)),r=l.slice();r[i-lo]+=2;
 for(let t=0;t<=H;t++){
  if(lo===0 && Math.max(l[0],r[0])>1)return false;
  if(t===H){if(i+H>=N){const keep=Math.max(0,Math.min(i,N-1-H)-lo+1);l=l.slice(0,keep);r=r.slice(0,keep);}return l.every((x,j)=>x===r[j]);}
  l=l.slice(1).map((x,j)=>Math.abs(x-l[j]));
  r=r.slice(1).map((x,j)=>Math.abs(x-r[j]));
 }
}
for(let i=0;i<N;i++)if(proposed[i]){
 attempt++;if(check(i))omitted++;else throw Error(['unverified',i]);
}
let l=base,h=new Int16Array(N),lane=null;
for(let depth=0;depth<=128;depth++){
 if(l[0]>1)throw Error(["wall",depth,l[0]]);
 if(depth===110){
  lane=[0,0];for(let i=0;i<N-depth;i++)lane[i&1]=Math.max(lane[i&1],l[i]);
 }
 if(depth===128){
  for(let i=0;i<N-depth;i++)if(l[i]>1)throw Error("deadline");
  break;
 }
 for(let i=0;i<N-depth-1;i++)h[i]=Math.abs(l[i]-l[i+1]);[l,h]=[h,l];
}
const nColorOnly=g.filter(x=>x<3).length;
console.log({N,prime:P.at(-1),attempt,omitted,read,nColorOnly,lane});

```
