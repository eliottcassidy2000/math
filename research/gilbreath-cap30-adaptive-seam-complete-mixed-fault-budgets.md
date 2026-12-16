# The cap-30 seam attains the perfect feedback budgets using only distinct physical depths

Take the 2,048 physical seam traces from [Littlewood's fixed-bank calculation](https://github.com/eliottcassidy2000/math/blob/bb1c6708e48599c6bfa6bc2d2e9c3f87f237dc98/research/littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md) and [Shannon's mixed-fault calculation](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md). The input is the physical seam alone, with no trusted wall and no moment side information. Each depth is tapped at most once. Its two possible replies are encoded relative to the baseline.

| Faults | Fixed distinct depths | Adaptive distinct depths |
|---|---:|---:|
| Clean | 11 | 11 |
| 1 flagged erasure | 12 | 12 |
| 2 flagged erasures | 16 | **13** |
| 3 flagged erasures | 20 | **14** |
| 1 false reply | 16 | **15** |
| 1 false reply and 1 flagged erasure | 20 | **16** |

The pure erasure column is [Euler's rank-greedy observation](https://github.com/eliottcassidy2000/math/blob/8cafd9b4c25521be47355c3143eeee56fb5c4e40/research/gilbreath-cap30-adaptive-erasure-sharp-11-plus-s.md): maintain the span of unerased masks. Any nonzero vector annihilating it hits at least four full-trace depths, so at most three flagged erasures cannot use up all available rank-increasing taps. The first s queries all erased gives the 11+s lower bound. This note proves the two false-reply entries. No case with 2t+s≥4 is possible (even adaptive): take two seams whose full traces differ at four depths and preassign common replies there by hiding up to s differences and splitting the remaining disputed depths between the two lie budgets.

## Information lower bounds

A depth-n binary adaptive procedure with one lie needs at least 2,048(n+1) possible transcripts, since each message's honest transcript and n single-lie transcripts are distinct (pad a shorter leaf if needed). This exceeds 2^n at n=14, but equals it at n=15. For a lie and an erasure, spend the erasure on the first query; 15 further binary replies are necessary. These arguments do not give a physically feasible choice of depths; that requires the following construction.

## Physical decoder in two stages

First obtain an independent set of 11 replies and solve for a provisional message. For the one-lie case use physical depths
```
116,46,80,93,122,69,94,32,104,86,114.
```
For the mixed case use
```
100,20,93,30,85,60,94,112,126,120,114.
```
If a tap in this second list is erased, replace it by the corresponding depth in
```
32,13,78,13,69,52,78,78,110,104,106.
```
Only one replacement can be made, so repeats between alternatives are harmless. None equals its erased depth or any successful basis depth on that branch. An erasure may instead occur in the second stage, in which case the original mixed basis is kept.

A received independent basis always gives some provisional vector. In its basis-output coordinates the true vector differs by zero, with its lie still available, or by one of eleven unit vectors, with the lie spent. XOR every subsequent physical reply with its predicted bit at the provisional vector. This is why one suffix tree per basis/erasure choice works for all 2,048 provisional vectors. With r successful binary replies left, a state with clean candidates A and spent candidates E has transcript weight (r+1)|A|+|E|. Try every unused depth that exactly halves that weight. Each inconsistency moves an A-candidate into E or removes an E-candidate. A flagged erasure removes only the physical depth, keeping the current state and the same r. The replay supplies a successful tree with four successful suffix bits, and verifies the entire tree by propagating actual candidate sets and distinct depth identities. For the mixed basis the suffix handles 74 terminal transcript classes when an erasure remains, and each of the eleven early-erasure alternatives handles 15 terminal classes.

In particular **feedback attains the perfect one-error sphere bound despite the nonexistence of a fixed perfect 15-depth bank**. The mixed decoder uses 16 distinct depths at most, four fewer than the sharp fixed bank. This is a synthetic finite seam theorem, neither the earlier moment-conditioned gap-tape code nor a result on arbitrary prime rows.

## Standalone replay

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}

const base=taps(0), sing=J.map((_,i)=>taps(1<<i));
const rm=base.map((x,t)=>sing.reduce((s,r,i)=>s|((r[t]!==x)<<i),0));
const nz=rm.flatMap((m,i)=>m?[[m,i]]:[]), lab=[...new Set(nz.map(z=>z[0]))];

const pc=m=>{let a=0;for(;m;m&=m-1)a++;return a;};
let dist=130;
for(let x=1;x<2048;x++){
 const v=taps(x);let n=0;
 for(let t=0;t<=129;t++){
  const b=pc(rm[t]&x)&1;n+=b;
  const a=b?sing[31-Math.clz32(rm[t]&-rm[t])][t]:base[t];
  if(v[t]!==a)throw Error('physical affine table');
 }
 dist=Math.min(dist,n);
}
if(dist!==4)throw Error('full distance');
function end(B,ignore,f){
 const co=new Int16Array(2048).fill(-1);co[0]=0;let span=[0];
 for(let j=0;j<B.length;j++){let a=rm[B[j]];if(co[a]>=0)return null;for(const m of span)co[m^a]=co[m]|1<<j;span=span.concat(span.map(x=>x^a));}
 const R=nz.filter(([m,t])=>!B.includes(t)&&!ignore.includes(t)).map(([m,t])=>[co[m]<<1,t]);
 function go(A,E,r,f,U){
  const x=A|E;if(!(x&(x-1)))return [];
  if(pc(E)+(r+1)*pc(A)>2**r||!r)return null;
  for(const [h,t] of R){
   if(U.includes(t))continue;let h0=A&~h,h1=A&h,E0=(E&~h)|h1,E1=(E&h)|h0;
   if(pc(E0)+r*pc(h0)!==2**(r-1)||pc(E1)+r*pc(h1)!==2**(r-1))continue;
   const b=U.concat(t);const z=go(h0,E0,r-1,f,b);if(!z)continue;
   const o=go(h1,E1,r-1,f,b);if(!o)continue;
   const e=f?go(A,E,r,f-1,b):[];
   if(e)return [t,z,o,e];
  }return null;
 }
 return go(1,4094,4,f,[]);
}
function overall(B){
 const tail=end(B,[],1);if(!tail)return null;
 const erased=[];
 for(let j=0;j<11;j++){
  let t0=B[j],found;
  for(const [,t] of nz)if(!B.includes(t)){let A=B.slice();A[j]=t;
   const alt=end(A,[t0],0);if(alt){found=[t,alt];break;}}
  if(!found)return null;erased.push(found);
 }
 return [B,tail,erased];
}

const B1=[116,46,80,93,122,69,94,32,104,86,114];
const B2=[100,20,93,30,85,60,94,112,126,120,114];
const only=end(B1,[],0),mixed=overall(B2);
if(!only||!mixed||mixed[2].map(x=>x[0]).join()!=="32,13,78,13,69,52,78,78,110,104,106")throw Error('witness');
function test(B,tree,missing,f){
 const coordinate=new Uint16Array(2048);for(let v=0;v<2048;v++)for(let i=0;i<11;i++)coordinate[v]|=(pc(v&rm[B[i]])&1)<<i;
 const pred=new Uint16Array(2048);for(let m=0;m<2048;m++)for(let j=0;j<2048;j++){if(coordinate[j]===m){pred[m]=j;break;}}
 if(new Set(coordinate).size!==2048)throw Error('not independent');
 let leaves=0;
 function walk(P,A,E,r,f,V){
  if(!P.length){if(pc(A|E)!==1)throw Error([A,E]);leaves++;return;}
  const [t,zero,one,nil]=P;
  if(V.includes(t)||!r)throw Error('physical reuse or overrun');
  let h=0;
  for(let j=0;j<=11;j++)h|=(pc(rm[t]&pred[j?1<<(j-1):0])&1)<<j;
  const A0=A&~h,A1=A&h, E0=(E&~h)|A1,E1=(E&h)|A0, C=V.concat(t);
  if(A0|E0)walk(zero,A0,E0,r-1,f,C);
  if(A1|E1)walk(one,A1,E1,r-1,f,C);
  if(f)walk(nil,A,E,r,f-1,C);
 }
 walk(tree,1,4094,4,f,B.concat(missing));return leaves;
}
const A=test(B1,only,[],0), M=test(B2,mixed[1],[],1), F=mixed[2].map(([t,p],i)=>{const B=B2.slice();B[i]=t;return test(B,p,[B2[i]],0);});
if(A!==15||M!==74||F.some(x=>x!==15))throw Error([A,M,F]);

```
