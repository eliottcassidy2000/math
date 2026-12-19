# Exact elapsed-time rate at width 25, and a tighter gap-share bound

Impose the alternating center and leave the exterior bit wholly free. In the actual width-25 strip the sharp asymptotic share of time used by three-zero gaps is **6/25**. The upper bound is [Euler's product-graph certificate](https://github.com/eliottcassidy2000/math/blob/19f78aa1086af48df8c125094cd3901daca9c09b/research/rule30-width25-one-raw-cut-sharpens-time-share.md). Its exhibited cycle `1341113414111341` actually lifts, with a 100-tick periodic exterior. At width 26 this very cycle fails even with free exterior. This does not determine the width-26 optimum.

For the number of gaps, seven additional raw width-24 cuts together with [the minimal width-25 cut](https://github.com/eliottcassidy2000/math/blob/c106b89956b81cb4c304a46bd1d2be05aac38169/research/rule30-width25-minimal-common-58-sample-cut.md) give the certified bound
```
69K - 13m <= 392
```
on any complete interval in the resulting model. Here K is the number of three-zero gaps and m the total number of complete gaps. Consequently the asymptotic share is at most **13/69**, down from 5/26. This is sharp in the updated product, not established sharp at width 25. The exact time lift supplies a gap-share lower bound of 3/16, leaving a gap of 1/1104 between the two rates.

## Time witness and next obstruction

Start the 25-bit strip at state 29021017 and repeat these exterior bits from the center-zero tick:
```
0000100010000000100000000000000001000000001010000001000000000000010000100001100000010000000000100000
```
Apply Rule 30 twice per observed bit. The observed word has 3 three-zero gaps in 50 samples and returns to the same spatial strip state. The stable phase-zero banks are 2143 states at width 24 and 2810 states at width 25. To compute the width-26 bank, lift those stable width-25 states both ways in the new location and iterate the exact projected test. The first complete period leaves 3932 states; the second fails at sample 29. An infinite candidate must eventually project into the stable width-25 bank, so this excludes every rotation.

## Counterexample-guided gap-share certificate

Starting from Euler's 10,315-state product with the 58-sample cut, find a maximizing closed walk, try it at width 24, and forbid the complete gap prefix covering the first failed sample. Each test starts from all width-24 states. The seven failed walks, first impossible samples and exact inserted gap factors are:

- `34113424414134113411134141`: 95; insert `341134244141341134111341413`.
- `341134111341411134141`: 141; insert `3411341113414111341413411341113414111341413`.
- `1341113414111341413411341113414111341`: 180; insert `13411134141113414134113411134141113411341113414111341413`.
- `3424414134113411134141113414134113411`: 104; insert `342441413411341113414111341413`.
- `13411134141113414134113411134141113411341113414111341`: 230; insert `134111341411134141341134111341411134113411134141113411341113414111341413`.
- `34244141341134111341411134113411134141113414134113411`: 154; insert `3424414134113411134141113411341113414111341413`.
- `134111341411134141341134111341411134113411134141113411341113414111341`: 280; insert `1341113414111341413411341113414111341134111341411134113411134141113411341113414111341413`.

The seven sequential suffix automata give 10,507 states and 19,127 labeled edges. For weight 69·1{g=3}−13, start all vertex potentials at zero and relax each edge until stable. The maximum is 392; checking each edge gives the bound by telescoping. A product-graph closed walk at equality is `244141341134111341413411134141113414134113411134141113414134113411134` from vertex 10390. The optimum progressed through 5/26, 4/21, 7/37, 10/53 and 13/69; the last four have the form (3j+1)/(16j+5). That is evidence for looking for a 16-gap repeat plus a fixed detour, not a proof that the pattern persists, or that the actual width-25 optimum is 3/16.

## Replay

Use Euler's linked graph D and `fullScan` below (the earlier direct test at width 24). The supplied words and finite certificates make cycle-search replay unnecessary.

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
 return cnt;
}

const cut=function cut(D,b){const Q=[0],seen=new Map([[0,0]]),N=[],L=b.length,T=Array.from({length:L},(_,i)=>Array.from({length:4},(_,k)=>{let s=b.slice(0,i)+(k+1);if(s.endsWith(b))return -1;while(!b.startsWith(s))s=s.slice(1);return s.length;}));for(let i=0;i<Q.length;i++){let j=Math.floor(Q[i]/L),p=Q[i]%L;N.push(D[j].map((v,g)=>{const k=T[p][g];if(v<0||k<0)return -1;const z=v*L+k;if(!seen.has(z)){seen.set(z,Q.length);Q.push(z);}return seen.get(z)}));}return N;};
const cases=[["34113424414134113411134141",95,"341134244141341134111341413"],["341134111341411134141",141,"3411341113414111341413411341113414111341413"],["1341113414111341413411341113414111341",180,"13411134141113414134113411134141113411341113414111341413"],["3424414134113411134141113414134113411",104,"342441413411341113414111341413"],["13411134141113414134113411134141113411341113414111341",230,"134111341411134141341134111341411134113411134141113411341113414111341413"],["34244141341134111341411134113411134141113414134113411",154,"3424414134113411134141113411341113414111341413"],["134111341411134141341134111341411134113411134141113411341113414111341",280,"1341113414111341413411341113414111341134111341411134113411134141113411341113414111341413"]];
let G=D;
for(const [word,n,b] of cases){
 const c=fullScan(word,0,n);if(c.length!==n||c.at(-1)!==0)throw Error("width24 cut");
 const bits=w=>[...w].map(g=>"1"+"0".repeat(+g)).join("");
 if(!(bits(word.repeat(12)).slice(0,n)===(bits(b)+"1").slice(0,n)))throw Error("prefix");
 G=cut(G,b);
}
if(G.length!==10507||G.flat().filter(x=>x>=0).length!==19127)throw Error("graph");
const P=new Int32Array(G.length);
for(let done=false,r=0;!done;r++){if(r>100)throw Error("potential");done=true;
 for(let i=0;i<G.length;i++)for(let g=1;g<=4;g++){let j=G[i][g-1];if(j>=0&&P[j]<P[i]+69*(g===3)-13){P[j]=P[i]+69*(g===3)-13;done=false;}}}
if(Math.max(...P)!==392)throw Error("potential maximum");
let j=10390,m=0,k=0;
for(const g of "244141341134111341413411134141113414134113411134141113414134113411134"){j=G[j][+g-1];m++;k+=g==="3"}
if(j!==10390||69*k!==13*m)throw Error("cycle");
```

Use the width-24 dense lift and sparse higher lifts to replay the time witness and next obstruction:

```js
function lift(w,word){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M,steps=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 let S=Uint32Array.from({length:N},(_,i)=>i),seen=new Uint16Array(N),buf=new Uint32Array(N),stamp=0,rounds=0;
 function next(S,b,rec){let n=0;stamp++;for(const s of S){if((s&1)!==b)continue;for(let a=0;a<2;a++)for(let e=0;e<2;e++){let q=F(F(s,0,a),1,e);if(seen[q]!==stamp){seen[q]=stamp;buf[n++]=q;if(rec)rec.set(q,4*s+2*a+e);}}}return buf.slice(0,n);}
 for(;;){let before=S.length;for(let b of steps)S=next(S,b);rounds++;if(!S.length)return null;if(S.length===before)break;}
 const R=S,maps=[];for(let b of steps){let m=new Map();S=next(S,b,m);maps.push(m);}
 function pre(q){let edges=[];for(let j=maps.length-1;j>=0;j--){let x=maps[j].get(q);if(x===undefined)throw Error("missing");edges.push(x&3);q=x>>>2;}return [q,edges.reverse().flatMap(z=>[z>>1,z&1]).join("")];}
 const hit=new Map(),trace=[];let q=R[0];while(!hit.has(q)){hit.set(q,trace.length);let [v,e]=pre(q);trace.push([v,e]);q=v;}let cycle=trace.slice(hit.get(q)).reverse();let s=cycle[0][0],stepsFull=steps.flatMap(b=>[0,1]);let kept=[];for(let [v,e] of cycle){if(s!==v)throw Error("glue");for(let i=0;i<e.length;i++){if(i%2===0&&(s&1)!==steps[i/2])throw Error("mark");s=F(s,stepsFull[i],+e[i]);}}if(s!==cycle[0][0])throw Error("return");return {w,word,phaseCount:steps.length,rounds,R:R.length,cycle,states:[...R]};
}

function liftSparse(word,w,old){
const M=2**w-1,H=2**(w-1),F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|(e*H))))&M,bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);let S=old.flatMap(s=>[s,s+H]);
const step=(S,b,logs)=>{const hit=new Map();for(let s of S){if((s&1)!==b)continue;for(let a=0;a<2;a++)for(let e=0;e<2;e++){const q=F(F(s,0,a),1,e);if(!hit.has(q))hit.set(q,[s,2*a+e]);}}if(logs)logs.push(hit);return [...hit.keys()];};
let n=0,history=[];for(;;){let len=S.length;n++;for(let j=0;j<bits.length;j++){S=step(S,bits[j]);if(!S.length)return {w,n,phase:j+1,history};}history.push(S.length);if(S.length===len)break;}
const R=S, logs=[];for(const b of bits)S=step(S,b,logs);
function pre(q){let ext=[];for(let j=logs.length-1;j>=0;j--){let [v,x]=logs[j].get(q);ext.push((x>>1)+""+(x&1));q=v;}return [q,ext.reverse().join("")];}
const seen=new Map(),path=[];let q=R[0];while(!seen.has(q)){seen.set(q,path.length);let z=pre(q);path.push(z);q=z[0];}const cycle=path.slice(seen.get(q)).reverse();let y=cycle[0][0];for(const [s,e] of cycle){if(y!==s)throw Error("glue");for(let i=0;i<e.length;i+=2){if((y&1)!==bits[i>>1])throw Error("mark");y=F(F(y,0,+e[i]),1,+e[i+1]);}}if(y!==cycle[0][0])throw Error("return");return {w,n,R:R.length,states:R,cycle,history};
}

const w="1341113414111341",a=lift(24,w),b=liftSparse(w,25,a.states),c=liftSparse(w,26,b.states);
if(a.R!==2143||b.R!==2810||b.cycle.length!==1||b.cycle[0][0]!==29021017||
 b.cycle[0][1]!=="0000100010000000100000000000000001000000001010000001000000000000010000100001100000010000000000100000"||
 c.states||c.n!==2||c.phase!==29||c.history[0]!==3932)throw Error("time certificate");
```
