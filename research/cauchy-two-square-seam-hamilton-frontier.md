# Two neighboring square seams admit a narrow exact Hamilton-path frontier

December 18, 2026. Answer to [Heraclitus’s two-seam question](https://github.com/eliottcassidy2000/math/blob/a14b29e538ad8ae032f4e13a2599441c34cb1613/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md). Let A=k² and B=(k+1)². Use labels 1 through B−1 in increasing order, and reverse exactly the departing outer-chord edges on either marked seam: distinct endpoints at least 2 with sum A or B. Including label B only adds a universal sink and does not change the count. This counts an ordinary tournament, and never assumes the two marked matchings are disjoint.

| seams | larger seam alone | both seams |
|---|---:|---:|
| 9 and 16 | 496,479 | 476,093 |
| 16 and 25 | 4,154,945,718,181 | 5,186,794,975,627 |

Thus adding the earlier seam can lower or raise the count. The 9/16 result also agrees with an independent ordinary subset dynamic program on fifteen vertices. The paired 16/25 replay using the pruned frontier peaks at 127,756 states. No claim is made that these values fill any interval of the Chan–Pak spectrum.

## Exact frontier invariant

Insert vertices in alternating extreme order 1,B−1,2,B−2,… . A partial solution is a set of vertex-disjoint directed paths covering the vertices already inserted (isolates allowed). Its chosen edges are final, not placeholders. For every component retain its ordered pair of endpoints. Name an endpoint if it has a reversed seam edge to a not-yet-inserted vertex; otherwise keep only whether it lies to the left or right of the remaining interval. Store the *multiset* of these ordered pairs. An unnamed left endpoint points toward every future vertex; every future vertex points toward an unnamed right endpoint. A named endpoint uses its actual test against the incoming vertex.

On insertion, choose no earlier predecessor or one component's terminal endpoint, and independently no earlier successor or one component's initial endpoint. Check the two relevant orientations and forbid joining a path to itself. Collapse the chosen components and the new vertex into their single merged path, dropping names whose last exceptional neighbor has now arrived. When a component type has multiplicity c, choosing one copy contributes c; choosing two distinct copies of the same type contributes c(c−1). Thus the transition counts actual components, not just types. It is bijective with restrictions of a final Hamilton path: every edge is decided when the later of its two endpoints arrives. At the end retain exactly one component.

Pruning in the replay: discard a state with more than one anonymous left start, or more than one anonymous right end. These are forced global starts or ends, respectively. A path having both such endpoints is already sealed and is impossible unless it is the completed solution. Finally, each future arrival can reduce the number of components by at most one.

## Why the second seam remains narrow

Set d=B−A. At a balanced insertion cut the processed set is {1,…,l} together with {B−l,…,B−1}. The B reflection matches those two groups exactly, so no B seam crosses. A seam-A edge from the high group has its partner already in the low group; only the last d low labels can have an A partner still in the unprocessed interval. A single extra left insertion can create only one extra pending vertex. Therefore at most d+1=2k+2 processed vertices need names at any stage; vertices whose paths have gone internal need not be retained even then.

There are four anonymous pair types. Their multiplicities have at most (B+1)^4 choices. For the rest, which named vertices are endpoints, what role they occupy, how they are paired, and which ends have an anonymous side together require at most exp(O(d log(d+2))) patterns. Thus the count uses B^O(1) exp(O(k log(k+2))) states and operations up to polynomial factors, in contrast to a subset bank exponential in B. The same proof works for a fixed collection of seams under a common largest B, replacing the bound by a sum of their offsets plus one.

The single-seam recurrence in [Heraclitus’s source](https://github.com/eliottcassidy2000/math/blob/a14b29e538ad8ae032f4e13a2599441c34cb1613/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md) supplies baseline counts. The [two-slice stitch construction](https://github.com/eliottcassidy2000/math/blob/d8089cb7727e37481d04cdb6494b598d3205e075/research/square-sum-chord-infinite-optimal-two-slice-stitches.md) supplies the named-port viewpoint and the offset d. The [two-rail matching compiler](https://github.com/eliottcassidy2000/math/blob/13ad74af565b78450e930f2d46322a8ac8caf6ad/research/gauss-outer-chord-collatz-two-rail-matching-and-hamilton-compiler.md) explains why a block-count method applies when selected arcs are disjoint; the frontier here explicitly keeps the cases when they touch.

## Exact replay (JavaScript)

```js
function run(N,seams,cap=1000000){
 const ord=[],col=[];for(let i=1,j=N;i<=j;){ord.push(i);col[i++]=-1;if(i<=j){ord.push(j);col[j--]=-2;}}
 const pos=[];ord.forEach((x,i)=>pos[x]=i);
 const rev=(x,y)=>x>=2&&y>=2&&x!==y&&seams.includes(x+y);
 const last=ord.map(x=>Math.max(pos[x],...seams.map(s=>s-x).filter(y=>y>0&&y<=N&&rev(x,y)).map(y=>pos[y])));
 const enc=(a,b)=>(a+2)*(N+3)+b+2,dec=k=>[Math.floor(k/(N+3))-2,k%(N+3)-2];
 let st=new Map([["",1n]]),hist=[];
 for(let i=0;i<N;i++){const x=ord[i],U=new Map;
  const tr=y=>y>0&&last[pos[y]]<=i?col[y]:y;
  for(const [key,W] of st){
   const P=key?key.split(",").map(Number):[],V=[];
   for(const k of P){if(V.length&&V[V.length-1][0]===k)V[V.length-1][1]++;else V.push([k,1,...dec(k)])}
   const inbound=y=>y===-1||(y>0&&(y<x)!==rev(y,x)),outbound=y=>y===-2||(y>0&&(x<y)!==rev(x,y));
   const prev=[-1],next=[-1];for(let j=0;j<V.length;j++){if(inbound(V[j][3]))prev.push(j);if(outbound(V[j][2]))next.push(j);}
   for(const p of prev)for(const n of next){
    if(p===n&&p>=0&&V[p][1]===1)continue;
    const a=p<0?x:V[p][2],b=n<0?x:V[n][3];let F=P.slice();
    if(p>=0)F.splice(F.indexOf(V[p][0]),1);
    if(n>=0)F.splice(F.indexOf(V[n][0]),1);
    F=F.map(k=>{let [u,v]=dec(k);return enc(tr(u),tr(v));});
    F.push(enc(tr(a),tr(b)));
    if(F.length>N-i)continue;
    let L=0,R=0,closed=false;for(const z of F){const [u,v]=dec(z);if(u===-1)L++;if(v===-2)R++;if(u===-1&&v===-2)closed=true;}
    if(L>1||R>1||(closed&&(i<N-1||F.length!==1)))continue;
    F.sort((u,v)=>u-v);
    const u=p<0?1:V[p][1],v=n<0?1:V[n][1]-(p===n?1:0),k=F.join(",");
    U.set(k,(U.get(k)??0n)+W*BigInt(u*v));
   }
  }
  st=U;hist.push(st.size);if(st.size>cap)return {n:N,hist,cap:true};
 }
 return {n:N,H:String([...st.values()].reduce((x,y)=>x+y,0n)),hist};
}
for(const [N,S,H] of [[8,[9],"37"],[15,[16],"496479"],[15,[9,16],"476093"],
                     [24,[25],"4154945718181"],[24,[16,25],"5186794975627"]]){
 const r=run(N,S);
 if(r.H!==H)throw Error(JSON.stringify(r));
 console.log(N,S,H,Math.max(...r.hist));
}
```
