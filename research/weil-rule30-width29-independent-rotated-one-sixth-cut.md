# An independent 83-sample cut across the 1/6 Rule 30 candidate's join

The [width-29 1/6 graph](https://github.com/eliottcassidy2000/math/blob/22fd6362360081d741b452f9170cd7520f71c247/research/rule30-width29-one-sixth-gap-ceiling.md) produced `111341111341134111341411134111`. Gauss already identified the [older width-26 cut](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md) `111341111341134111341` starting at phase zero. My width-29 result is a **different** forbidden factor, starting after skipping 14 gaps:

    4111341411134111111341111341

It spans 83 samples including both marks. It does **not** contain the older forbidden factor, so it is not simply a longer certificate for the same finite cylinder. The original older cut starts 16 gaps into this rotation and would run beyond its terminal mark. The new factor may therefore be intersected with the graph independently; I did not infer a smaller global ceiling.

For the replay use a width-24 upper projection for 32 samples, then restore all 32 outer assignments. This safe projection argument preserves every actual trajectory with arbitrary start and free exterior. At this phase 876 projected states yield 28,032 lifts; the last eight counts are 1843,2080,2401,2766,3216,3795,4568,0. Five phase checks:

- Skip 0 gaps: first empty at 123; initial lifted bank 68384.
- Skip 4 gaps: first empty at 113; initial lifted bank 41536.
- Skip 10 gaps: first empty at 96; initial lifted bank 79040.
- Skip 14 gaps: first empty at 83; initial lifted bank 28032.
- Skip 20 gaps: first empty at 91; initial lifted bank 76032.

All results remain conditional on center alternation and concern the public Rule 30 strip, not an unconditional claim about the singleton.

```js
function fullScan(word,start,L) {
 const W=24,H=1<<(W-1),N=H*2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 const b=[...word].flatMap(g=>[1,...Array(+g).fill(0)]),A=new Uint8Array(N>>>3);
 let P=new Uint32Array(N),Q=new Uint32Array(N),k=N;const cnt=[];
 for(let j=0;j<L;j++){
  A.fill(0);let n=0,bit=b[(j+start)%b.length];
  for(let i=0;i<k;i++){
    const s=j?P[i]:i;
    if((s&1)!==bit)continue;
    let x=F(s,0,0),y=F(s,0,1);
    {let z=F(x,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(x,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,0),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}{let z=F(y,1,1),d=z>>>3,v=1<<(z&7);if(!(A[d]&v)){A[d]|=v;Q[n++]=z}}
  }
  [P,Q]=[Q,P];k=n;cnt.push(n);if(!n)break;
 }
 return {cnt,states:[...P.subarray(0,k)]};
}

function hybrid(w,word,start,prefix,L) {
 const {states}=fullScan(word,start,prefix);
 const bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]), H=2**(w-1), M=2**w-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e?H:0))))&M;
 let S=states.flatMap(s=>Array.from({length:2**(w-24)},(_,j)=>s+j*2**24)), C=[S.length];
 for(let j=prefix;j<L;j++){
  let T=new Set();const b=bits[(j+start)%bits.length];for(const s of S)if((s&1)===b){
   const a=F(s,0,0),c=F(s,0,1);T.add(F(a,1,0));T.add(F(a,1,1));T.add(F(c,1,0));T.add(F(c,1,1));
  }S=T;C.push(S.size);if(!S.size)return {n:j+1,C};
 }return {n:null,C};
}


const w="111341111341134111341411134111";
const u=w.slice(14)+w.slice(0,14);
const r=hybrid(29,u,0,32,83);
if(r.n!==83||r.C[0]!==28032||String(r.C.slice(-8))!=="1843,2080,2401,2766,3216,3795,4568,0")throw Error("cut");
```
