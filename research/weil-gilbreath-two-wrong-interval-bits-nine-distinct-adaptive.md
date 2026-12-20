# Two silent errors in the row-161 interval certificate: nine distinct adaptive queries

Keep the ten [baseline divisibility tests](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md), standard bands and parity, and start 3, on the 2,097,152-gap fixture. For certifying the actual binary row 161, **two wrong interval bits require exactly nine adaptive attempts if no interval is reread**. No extra prime or exact raw magnitude is used. Queries ask whether a named interval subtotal has its reference residue mod 3. This fills the gap between [eight adaptive reports allowing rereads](https://github.com/eliottcassidy2000/math/blob/5a73d0fa2b8f6f511f4583960aee5822bc60ea20/research/littlewood-gilbreath-two-million-adaptive-any-interval-faults.md) and [twelve fixed distinct reports](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md).

**Upper bound.** Use only the 15 intervals on the six cuts (1094424,1319933,1319934,1319935,1319943,1319945). As in [the six-cut mixed-fault calculation](https://github.com/eliottcassidy2000/math/blob/3cc53e3206b316246153b799700a979b03284f6e/research/euclid-gilbreath-six-cut-mixed-fault-eight-adaptive-twelve-fixed.md), there are only 32 cut patterns. The middle three shift indicators have masks 0, 2, 6 or 14; the other three indicators are independent. The first four cuts can shift negatively, the last two positively. An interval agrees iff the two cut shifts agree mod 3. A pattern is sufficient for the actual certificate whenever its first and last two cuts have zero shifts and at least one of the three middle cuts has zero shift, by the [alternate two-interval banks](https://github.com/eliottcassidy2000/abstract-structures/blob/3ac14e9d3572a23585f0889fc668ca9de42b5e13/abstract-concepts/gilbreath-two-million-two-intervals-mixed-erasure.md). Conservatively treat all other patterns as bad. The exact search finds a strategy at depth nine.

**Lower bound for intervals at arbitrary positions.** Keep the actual tape and 26 explicitly checked bad tapes. Each bad tape changes marked prime positions **only at those six cuts**. Thus an interval with both endpoints there is one of the 15 single-use comparisons. An interval with exactly one endpoint there gives a singleton query for the lower-bound family. Allow *unlimited copies* of each singleton query, an enlargement of the observer. Two external endpoints give a constant bit and can be skipped. Even this enlarged observer cannot finish in eight attempts. The three changed singleton-bracketed blocks used for the witnesses start at 1094423, 1319932 and 1319942; every listed alternate candidate passes the ten baseline tests and keeps the original endpoint. This lower bound does not require the certifier to restrict its chosen interval endpoints to the six named cuts.

**Replay.** Keep three candidate sets indexed by 0, 1 or 2 reports disagreeing so far, and the unused interval mask. Test both answer branches. Stop with acceptance once no bad candidate survives, or rejection once the actual tape is impossible. Other good tapes need not be accepted if their transcripts are inconsistent with the actual one. The search therefore certifies the actual tape, not full minimax identification on all compatible tapes.

```js
const witnesses=[[1,[0,3,0],1094274,2],[3,[0,2,0],1094274,2],[7,[0,1,0],1094274,2],[14,[1,0,0],1319782,2],[15,[0,0,0],1094274,2],[16,[1,3,3],1319814,8],[17,[0,3,3],1094274,2],[19,[0,2,3],1094274,2],[22,[1,1,3],1319814,8],[23,[0,1,3],1094274,2],[30,[1,0,3],1319814,6],[31,[0,0,3],1094274,2],[32,[1,3,1],1319814,6],[33,[0,3,1],1094274,2],[35,[0,2,1],1094274,2],[38,[1,1,1],1319814,6],[39,[0,1,1],1094274,2],[46,[1,0,1],1319782,2],[47,[0,0,1],1094274,2],[48,[1,3,4],1319814,8],[49,[0,3,4],1094274,2],[51,[0,2,4],1094274,2],[54,[1,1,4],1319814,8],[55,[0,1,4],1094274,2],[62,[1,0,4],1319814,4],[63,[0,0,4],1094274,2]];
const positions=[1094423,1319932,1319942], cuts=[1094424,1319933,1319934,1319935,1319943,1319945];
const Q=[3,5,13,43,47,67,193,761,1223,1409];
const options=[
 [[7,6],[9,4]],
 [[3,3,15,5],[3,3,17,3],[3,5,15,3],[5,3,15,3]],
 [[12,105,12,18,14],[12,105,14,16,14],[12,105,14,18,12],[14,103,12,18,14],
  [14,103,14,16,14],[14,103,14,18,12],[14,105,12,16,14],[14,105,12,18,12]]
];
// Audit the 26 hard tapes. All untouched sites stay on the true fixture.
const N=2097152,S=new Uint8Array(35000000),P=[];
for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){
 P.push(p);for(let i=p*p;i<S.length;i+=p)S[i]=1;
}
if(P.at(-1)!==34136077)throw Error("fixture");
P.shift();
const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
function low(x){return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)}
for(const [mask,path,j,y] of witnesses){
 const changed=new Map;let actualMask=0;
 for(let b=0;b<positions.length;b++){
  const l=positions[b],o=options[b][path[b]];let n=P[l];
  for(let t=0;t<o.length;t++){
   const i=l+t,z=o[t],v=raw[i];
   if(z!==v){if(v<3||Math.abs(z-v)!==2||low(z)!==low(v))throw Error("band");changed.set(i,z);}
   n+=2*z;
   if(n!==P[i+1]){
    const k=cuts.indexOf(i+1);if(k<0||n-P[i+1]!== (k<4?-4:4)||Q.some(p=>n!==p&&n%p===0))throw Error("cut or wheel");
    actualMask|=1<<k;
   }
  }
  if(n!==P[l+o.length])throw Error("endpoint");
 }
 if(actualMask!==mask)throw Error("witness mask");
 const a=Uint8Array.from({length:162},(_,k)=>changed.get(j+k)??raw[j+k]);
 for(let n=161;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
 if(a[0]!==y||y<=1)throw Error("witness does not spoil the row");
}
function decision(X,isBad,maxDepth,neutral){
 const F=2**X.length-1,U0=32767,sign=[1,1,1,1,2,2,0],E=[];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
 if(neutral)for(let i=0;i<6;i++)E.push([i,6]); // unlimited probes of each neutral type
 const M=E.map(([i,j])=>X.reduce((m,x,k)=>m|((((x>>i&1)*sign[i])!==((x>>j&1)*sign[j]))<<k),0));
 const bad=X.reduce((m,x,k)=>m|(isBad(x)<<k),0),memo=new Map;
 function go(A,B,C,U,d){
  if(!((A|B|C)&1)||!((A|B|C)&bad))return true;
  if(!d)return false;
  const key=[A,B,C,U,d].join(",");if(memo.has(key))return memo.get(key);
  for(let i=0;i<M.length;i++)if(i>=15||(U>>i&1)){
    const w=M[i],v=F^w,un=i>=15?U:U^(1<<i),a=A&v,b=(B&v)|(A&w),c=(C&v)|(B&w),
       x=A&w,y=(B&w)|(A&v),z=(C&w)|(B&v);
    if(un===U&&((a===A&&b===B&&c===C)||(x===A&&y===B&&z===C)))continue;
    if(go(a,b,c,un,d-1)&&go(x,y,z,un,d-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return go(F,0,0,U0,maxDepth);
}
const X=[];for(let i of [0,1])for(let b of [0,2,6,14])for(let c of [0,16,32,48])X.push(i|b|c);
const bad=x=>!!(x&49)||(x&14)===14;
if(decision([0,...witnesses.map(w=>w[0])],x=>x!==0,8,true))throw Error("lower search");
if(!decision(X,bad,9,false))throw Error("upper search");
```
