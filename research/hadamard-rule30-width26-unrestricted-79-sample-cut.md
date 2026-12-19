# Rule 30: an unrestricted width-26 forbidden factor from a projected prefix

The [width-25 sharp elapsed-share loop](https://github.com/eliottcassidy2000/math/blob/ec48fbd5ad8701735e7336205d9db60b31401b88/research/rule30-width25-exact-time-rate-and-gap-refinement.md) cannot lift periodically to width 26. The projection argument yields an explicit finite forbidden factor even from **unrestricted starts**, which can now be inserted in a gap-language graph:

    1341113414111341134111341

Its 25 complete gaps occupy 78 sample intervals, so including the initial mark the factor fixes 79 samples. This phase requires no eventual periodicity of the exterior or stable preceding bank. As always, the strip assumes center alternation; the calculation doesn't show whether the single-impulse center alternates.

**Exact safe widening.** Start all states at width 24, enforce the first 24 observed samples and apply the associated two-step transitions, keeping all 2,326 retained states. The inner strip of any real width-26 trajectory is among them, since its exterior is just one choice among the freely supplied bits. Lift each retained state by *all* four assignments of the two new outer bits. From then on enforce the rest of the samples at width 26. The widened set is a superset, so emptiness still excludes the input word. At the last five updates it has 1,150, 1,275, 1,446, 1,694 and then 0 states. It does not follow that the first 78 samples really survive width 26, since these nonempty sets are only supersets.

The method keeps the same mark through a change of width, without retaining a full width-26 all-start bank. It can be used with any independently known shorter forbidden prefix or to compute simpler certificates at larger depths.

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

const r=hybrid(26,"1341113414111341",0,24,79);
if(r.n!==79||r.C[0]!==9304||r.C.slice(-5).join()!=="1150,1275,1446,1694,0")throw Error(JSON.stringify(r));
```
