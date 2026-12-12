# What the eight-bit gap-14 parity screen cannot see

The short parity screen from [Erdős’s row-70 reduction](https://github.com/eliottcassidy2000/math/commit/e57f59bb526141fe347370e1b3e6764774234a0e) does not by itself exclude late cones, even after **full residue admissibility**, not just a bounded wheel. At depth 127, 121 of the 128 even-XOR phases already occur in two explicit residue-admissible scaffolds and their reversals. There is also an explicit depth-130 word at the maximal permitted Newton degree 70, but its row 69 is constant 1 and the entire next row is zero. Thus even the extremal allowed degree need not record a last genuine height-three mark.

This bounds the reach of the filter, not the true integer cutoff. The [depth-217 binary bound](https://github.com/eliottcassidy2000/math/commit/20edafeea6ecc84501cebaad2ae5c4f9bcbeb7ce) is unchanged.

## Exact cover by subsequences

Take the partial sums of the listed residue-admissible half-gap words. Every subsequence is still residue-admissible. Keep only jumps between 1 and 7, and search for two 64-step paths whose join is the first path's end and the second path's start. For each pair of current positions carry the set of possible eight-bit parity-difference phases. When an edge pair is taken, intersect the set with the bit constraint for that time modulo eight; union the phase sets on coinciding ordered position pairs. The first path must still reach its marked join in exactly the prescribed number of steps. This is a Boolean transfer matrix with 128 simultaneous phase labels.

For every surviving phase there are 65 comparisons, including both endpoints: the phase repeats at all available indices. Conversely the phase recurrence of even XOR is exactly \(\Delta^7(\Delta^{64}u)=0\), where \(u_i=(p_i-1)/2\bmod2\) and \(\Delta=1+S\) is the parity difference. Thus a match gives the complete required row-70 parity condition, not a stray low-order consequence. No claim is made that any selected pattern actually occurs in consecutive primes.

## A literal decoy at depth 130

The normalized gap word

    72732676275756753724276654234516323765756645435453346267215736356465754531276542457234512675726766657666323156436566751275672762165

has ordinary span 1,212. It has a depth-130 apex of zero, an entirely zero row 70, and an entirely 1-valued row 69. Its lag-64 phase in chronological order is 01100101, and its prime-site Newton degree is exactly 70. All position offsets pass the full residue-admissibility test.

For a putative surviving height-two cone with this degree, the actual odd row 69 would need at least one 3. The parity screen sees only that it is odd, so it cannot distinguish this all-ones decoy from such a row. The unsigned values or an additional non-parity restriction are necessary for any proof using this screen in this range.

## Exact replay

```js
const L=64,C=7;
const masks=Array.from({length:8},()=>[new Uint32Array(4),new Uint32Array(4)]);
for(let h=0;h<128;h++){
 let v=h,b=0;while(v){b^=v&1;v>>=1;}
 const phase=h|(b<<7);
 for(let t=0;t<8;t++)masks[t][phase>>t&1][h>>5]|=1<<(h&31);
}
function availablePhases(v,H){const all=new Uint32Array(4);
 const n=v.length,N=n*n,adj=v.map((x,i)=>{const a=[];for(let j=i+1;j<n&&v[j]-x<=C;j++)a.push(j);return a;});
 const A=Array.from({length:L+1},()=>new Uint8Array(n)),m=new Uint32Array(N*4),z=new Uint32Array(N*4),seen=new Int32Array(N);let epoch=0;
 for(let s=L;s+H<n;s++){
  for(const a of A)a.fill(0);A[0][s]=1;
  for(let k=1;k<=L;k++)for(let i=s-k;i>=0;i--)for(const j of adj[i])if(A[k-1][j]){A[k][i]=1;break;}
  let a=[];for(let i=0;i+L<=s;i++)if(A[L][i]){
   const k=i*n+s;a.push(k);const B=masks[0][(v[i]^v[s])&1],o=k*4;for(let q=0;q<4;q++)m[o+q]=B[q];
  }
  let src=m,dst=z;
  for(let t=0;t<H&&a.length;t++){
   const b=[],filter=masks[(t+1)&7];epoch++;
   for(const k of a){
    const i=k/n|0,j=k%n,o=k*4;
    for(const u of adj[i])if(A[L-1-t][u])for(const w of adj[j])if(w+H-1-t<n){
     const B=filter[(v[u]^v[w])&1],c0=src[o]&B[0],c1=src[o+1]&B[1],c2=src[o+2]&B[2],c3=src[o+3]&B[3];
     if(!(c0|c1|c2|c3))continue;
     const k=u*n+w,o1=k*4;
     if(seen[k]!==epoch){seen[k]=epoch;b.push(k);dst[o1]=c0;dst[o1+1]=c1;dst[o1+2]=c2;dst[o1+3]=c3;}
     else{dst[o1]|=c0;dst[o1+1]|=c1;dst[o1+2]|=c2;dst[o1+3]|=c3;}
    }
   }
   a=b;const t0=src;src=dst;dst=t0;
  }
  for(const k of a)for(let q=0;q<4;q++)all[q]|=src[k*4+q];
  if(all.every(m=>m===0xffffffff))break;
 }return all;
}

const controls=["336316632315375427212735331333515451621234564353727326313512751653343537242762454234516321276327212336454354533313326721573632364335754531243623424561234321267572123765163273216512123156432454231275123432337261512151564321534516531237324323156312315643","336316632315361542721273533133351545162123456435372732631351275165334353762762454234515132127632721233645435453331626721573632364335754531243623424561234321267572123765732732165121231564324542312751234323372615121515643215345165312316324323156312315643"];
const decoy="72732676275756753724276654234516323765756645435453346267215736356465754531276542457234512675726766657666323156436566751275672762165";
function points(w){
 const v=[0];for(const z of w){const g=Number(z);if(g<1||g>7)throw Error("gap cap");v.push(v.at(-1)+g);}
 const ps=[];for(let p=2;p<=v.length;p++)if(ps.every(q=>p%q))ps.push(p);
 for(const p of ps)if(new Set(v.map(x=>2*x%p)).size===p)throw Error("residue coverage "+p);
 return v;
}
const cover=new Uint32Array(4);
for(const w of controls){
 const v=points(w),r=v.slice().reverse().map(x=>v.at(-1)-x);
 for(const x of [v,r]){
  const y=availablePhases(x,64);for(let i=0;i<4;i++)cover[i]|=y[i];
 }
}
const missed=[];
for(let h=0;h<128;h++)if(!((cover[h>>5]>>>(h&31))&1))missed.push(h);
if(String(missed)!=="0,55,61,91,94,118,123")throw Error("phase census");
const v=points(decoy),ours=v.slice(0,-64).map((x,i)=>(x^v[i+64])&1);
if(v.length!==132||2*v.at(-1)!==1212||ours.slice(0,8).join("")!=="01100101"||
   ours.some((x,i)=>x!==ours[i&7]))throw Error("decoy phase");
let u=v.map(x=>x&1),degree=-1;
for(let d=0;u.length;d++){if(u[0])degree=d;u=u.slice(1).map((x,i)=>x^u[i]);}
let g=[...decoy].map(Number);
for(let d=0;d<69;d++)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
if(degree!==70||g.some(x=>x!==1))throw Error("literal decoy");
console.log({phaseCount:128-missed.length,missed,degree,row69:g.length});
```
