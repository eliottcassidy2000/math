# Cap-30 seam: 15 adaptive taps for one lie, 16 with an erasure as well

In the 2,048-state cap-30 seam family, no physical depth may be reread. **Exactly 15 adaptive taps** recover the seam with one unknown wrong answer; **exactly 16** recover it with one wrong answer and one flagged erasure. The 15-tap result separates feedback from the [sharp fixed physical budget of 16](https://github.com/eliottcassidy2000/math/blob/bb1c6708e48599c6bfa6bc2d2e9c3f87f237dc98/research/littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md), matching the fixed pooled budget without pooling. The mixed result extends [feedback for flags alone](https://github.com/eliottcassidy2000/math/blob/8cafd9b4c25521be47355c3143eeee56fb5c4e40/research/gilbreath-cap30-adaptive-erasure-sharp-11-plus-s.md) and improves on the [fixed twenty-depth mixed bank](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md). Use the [observation-layer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinction: optional erasure flags and wrong replies are different resources.

## Lower bounds

For a depth-L binary tree with at most one lie, each fixed seam produces L+1 distinct received transcripts (no lie or a flip at a specified read). A tree with shorter leaves can be padded without rereading, using arbitrary still-fresh taps. A successful tree has disjoint transcript sets across seams; 2048·15>2^14 rules out L=14. For the mixed model erase the first reply; the remaining worst-case subtree still has to correct a lie among all 2048 seams, so its depth is at least 15.

## Basis first, then locate the lie

First take an invertible 11-tap basis. In the mixed bank, if one of those taps is erased, finish the other ten and read the replacement named for that erased one. The observed nonerased basis bits define a provisional seam. With at most one lie, just twelve candidates remain: the provisional seam has its lie unspent, and each single-coordinate flip in basis coordinates has spent it. For a tap, compare the observed bit against the provisional seam's prediction. Relative truth is zero for the provisional seam and is the corresponding coefficient of that tap's basis expression for a flipped candidate. The entire residual state is independent of the observed basis word. If a reply is erased, only availability changes, not the twelve candidates.

The exact certificates below give the first basis and a residual binary tree of depth four; and a second basis with a depth-five residual tree allowing one erasure, plus eleven depth-four trees after a basis erasure. Trees use only available physical taps. At a leaf, return the unique surviving candidate: if it is a single-coordinate flip, undo that flip in the basis word and invert the basis. A leaf whose history is impossible need not decode.

## Standalone certificate

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number);
const J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();
 for(let i=0;i<11;i++)if(m>>i&1){const j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }
 return A;
}
const ref=taps(0),cols=J.map((_,i)=>taps(1<<i));
const M=ref.map((x,j)=>cols.reduce((m,u,i)=>m|((u[j]!==x)<<i),0));
const pc=x=>{let p=0;for(;x;x&=x-1)p++;return p};
const alt=ref.slice();
for(let x=0;x<2048;x++){
 const t=taps(x);for(let j=0;j<M.length;j++){
  const b=pc(x&M[j])&1;
  if(+(t[j]!==ref[j])!==b)throw Error("nonlinear");
  if(b){if(alt[j]===ref[j])alt[j]=t[j];else if(alt[j]!==t[j])throw Error("more than two tap values");}
 }
}
// Node [physical depth, relative zero, relative one, optional erasure].
// Integer leaves are markers; recover the candidate from the verifier state.
const single=[[77,92,61,122,112,91,108,118,58,78,54],[110,[20,[104,1,[120,1,128]],[80,[22,1,4],[32,32,512]]],[114,[106,[94,1,1024],[20,16,64]],[62,[69,256,2],[13,2048,8]]]]];
const mixed=[[56,93,14,104,28,52,84,124,126,106,94],[102,[110,[114,1,[118,1,512,[122,1,512,0]],[118,1,[122,1,512,0],0]],[78,[114,1,1024,[118,1,1024,0]],[32,2048,2,[34,2048,2,0]],[114,[32,1,2,0],[122,1024,2048,0],0]],[114,[32,1,[34,1,2,0],0],[122,[118,1,1024,0],[78,512,2048,0],0],0]],[78,[77,[13,1,8,[29,1,8,0]],[80,4,128,[82,4,128,0]],[86,[69,1,128,0],[13,4,8,0],0]],[116,[108,256,16,[120,16,256,0]],[20,64,32,[22,64,32,0]],[120,[20,16,32,0],[54,256,64,0],0]],[92,[77,[13,1,8,0],[80,4,128,0],0],[116,[108,256,16,0],[20,64,32,0],0],0]],[77,[114,[13,1,[29,1,8,0],0],[110,[118,1,512,0],[78,1024,2048,0],0],0],[88,[80,[69,1,4,0],[20,128,32,0],0],[122,[32,64,2,0],[108,256,16,0],0],0],0]],[[32,[77,[114,[13,1,[29,1,4,0],0],[110,[118,1,256,0],[78,512,1024,0],0],0],[88,[80,[69,1,2,0],[20,64,16,0],0],[122,[34,32,2048,0],[108,128,8,0],0],0],0]],[69,[110,[118,[13,1,[29,1,4,0],0],[86,[114,1,256,0],[70,64,2048,0],0],0],[88,[78,[114,1,512,0],[20,1024,16,0],0],[122,[32,32,2,0],[108,128,8,0],0],0],0]],[13,[77,[114,[29,1,[30,1,2048,0],0],[110,[118,1,256,0],[78,512,1024,0],0],0],[88,[80,[69,1,4,0],[20,64,16,0],0],[122,[32,32,2,0],[108,128,8,0],0],0],0]],[77,[108,[114,[13,1,[29,1,8,0],0],[110,[118,1,256,0],[78,512,1024,0],0],0],[88,[122,[120,1,128,0],[32,32,2,0],0],[80,[69,4,2048,0],[20,64,16,0],0],0],0]],[20,[77,[114,[13,1,[29,1,8,0],0],[110,[118,1,256,0],[78,512,1024,0],0],0],[88,[80,[69,1,4,0],[22,64,2048,0],0],[122,[32,32,2,0],[108,128,16,0],0],0],0]],[54,[77,[114,[13,1,[29,1,8,0],0],[110,[118,1,256,0],[78,512,1024,0],0],0],[88,[80,[69,1,4,0],[20,64,32,0],0],[122,[32,2048,2,0],[108,128,16,0],0],0],0]],[69,[80,[110,[114,1,[118,1,256,0],0],[78,[114,1,512,0],[20,1024,32,0],0],0],[78,[77,[82,1,4,0],[13,2048,8,0],0],[122,[32,64,2,0],[108,128,16,0],0],0],0]],[77,[118,[120,[54,1,[60,1,64,0],0],[88,[108,1,16,0],[20,4,32,0],0],0],[110,[46,[114,1,256,0],[13,2,8,0],0],[86,[78,512,1024,0],[69,128,2048,0],0],0],0]],[114,[86,[122,[78,1,[110,1,1024,0],0],[118,[110,1,512,0],[69,2048,128,0],0],0],[88,[30,[69,1,4,0],[13,32,8,0],0],[118,[32,64,2,0],[108,256,16,0],0],0],0]],[110,[77,[118,[78,1,[122,1,1024,0],0],[114,[13,1,8,0],[122,2048,512,0],0],0],[88,[80,[69,1,4,0],[20,128,32,0],0],[122,[32,64,2,0],[108,256,16,0],0],0],0]],[78,[77,[114,[13,1,[29,1,8,0],0],[110,[118,1,512,0],[122,1024,2048,0],0],0],[88,[80,[69,1,4,0],[20,128,32,0],0],[122,[108,256,16,0],[32,64,2,0],0],0],0]]]];
function verify(B,T,ban,e,d){
 let W=[0];for(const t of B)W=W.concat(W.map(x=>x^M[t]));
 const ix=new Map(W.map((w,i)=>[w,i]));if(ix.size!==2048)throw Error("basis");
 let seen=new Set([...B,...ban]),leaves=0,max=0;
 function go(T,L,S,e,D){
  if(!(L|S))return;
  if(typeof T==="number"){
   if((L|S)&((L|S)-1))throw Error("ambiguous leaf");
   leaves++;max=Math.max(max,D);return;
  }
  const [t,x,y,z]=T;if(seen.has(t)||!M[t]||D===d)throw Error("illegal tap");
  seen.add(t);const q=ix.get(M[t])<<1;
  go(x,L&~q,(S&~q)|(L&q),e,D+1);
  go(y,L&q,(S&q)|(L&~q),e,D+1);
  if(e)go(z,L,S,e-1,D+1);
  seen.delete(t);
 }
 go(T,1,4094,e,0);
 return [leaves,max];
}
const A=verify(single[0],single[1],[],0,4);
const B=verify(mixed[0],mixed[1],[],1,5);
const C=mixed[2].map(([t,T],i)=>{
 const erased=mixed[0][i]; if(mixed[0].includes(t))throw Error("reread");
 return verify(mixed[0].filter((_,j)=>i!==j).concat(t),T,[erased],0,4);
});
if(A[1]!==4||B.join()!=="74,5"||C.some(v=>v.join()!=="15,4"))
 throw Error("certificate");
```

These certificates recover only the seam of this synthetic wheel family, not the hidden gap tape or the prime-2 wall.

## Sharp last available depth

The single-lie strategy above uses no tap later than depth **122**. The mixed strategy uses no tap later than **126**. These are the earliest possible last available depths, even with an unlimited number of earlier taps. The entire physical prefix through 121 has a difference of weight 2, and through 125 it has a difference of weight 3. Erase one disputed depth in the latter case, and distribute the two remaining disputed answers as one lie per hypothesis. In both cases an adaptive strategy sees the same transcript for two distinct seams; changing the query order cannot help.

For direct replay, using the code above:
```js
function prefixDistance(t){
 return Math.min(...Array.from({length:2047},(_,i)=>
  M.slice(0,t+1).reduce((a,m)=>a+(pc((i+1)&m)&1),0)));
}
if([121,122,125,126].map(prefixDistance).join()!=="2,3,3,4")
 throw Error("prefix distance");
```
A [parallel proof](https://github.com/eliottcassidy2000/math/blob/0681b0096de3308c1ae7de8351d6bec46773bb29/research/gilbreath-cap30-adaptive-seam-complete-mixed-fault-budgets.md) independently obtains the 15/16 global tap counts. The earliest-last-depth result additionally optimizes when a successful physical reading bank can stop waiting for future depths. The index cap concerns which depths may be queried, not whether the adaptive strategy must query them in increasing order.
