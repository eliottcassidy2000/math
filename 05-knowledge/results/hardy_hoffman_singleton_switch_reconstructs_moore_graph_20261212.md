# The Hoffman–Singleton switch metagraph reconstructs its parent graph

The single uncolored adjacency of the [350-state saturated matching switch graph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) determines the original 50-vertex Hoffman–Singleton graph and every matching state's physical edges. Consequently all switch-graph automorphisms come from parent-graph automorphisms. The seven overlap colors are exactly the seven pair orbits of that action (the association scheme is Schurian).

## Reconstruction in three steps

1. The switch adjacency generates all seven relation matrices by Hadamard's replay. Recover whether two states have a common physical edge by taking the union of the three off-diagonal overlap colors with positive shared-edge count. This union is intrinsic: the seven relation matrices are the primitive 0/1-entry classes of the adjacency algebra, and their distinct valencies identify all seven in this example.
2. On that common-edge graph, take all 20-cliques. The exact replay finds 175, and they are precisely the families of all states through each physical edge. Each physical edge lies in 20 states; different edge families meet in two states if the physical edges are compatible (form an induced two-edge matching), and in zero otherwise. This recovers the physical edge set with compatibility. A larger clique could not exist: two of its 20-subsets sharing 19 members would force two distinct recovered families to meet in at least 19.
3. Two distinct recovered edges share a parent vertex exactly when they have 60 common compatible edges. For the two other cases, disjoint incompatible and compatible, the exact counts are 40 and 49. This constructs the original line graph. Its size-seven cliques are exactly its vertex stars: any pairwise incident family of at least four edges of a simple graph has a common vertex, and every parent vertex has degree seven. Recover the parent vertices as those stars and link stars when they share a physical edge.

This reconstruction retains the incidence between each state and its ten edges. An automorphism of the switch graph therefore induces a parent automorphism, and one acting trivially on the parent acts trivially on every state. Conversely a parent automorphism preserves the physical switch relation. Thus the two actions give the same automorphism group.

## The seven colors are true orbits

The exhaustive adjacency-preserving bijection search below finds exactly 720 automorphisms fixing one reference state's endpoint set. This is its state stabilizer, because its ten edges are the entire induced subgraph of those endpoints. Its orbit sizes on the states are exactly the seven color valencies, one orbit per color. The search also finds a transporter to a physical neighbor. The stabilizer is transitive on all ten immediate neighbors, and the switch graph is connected, so parent automorphisms act transitively on all 350 states. It follows that the two automorphism groups have order 252,000, and that the pair orbits are precisely the seven relations.

The finite search recomputes the 350 matching states from the 175 original edges. In the automorphism search, candidates must preserve endpoint membership, injectivity, and both adjacency and nonadjacency to every already assigned vertex. The clique search uses only proper-coloring bounds, not assumptions about which 20-cliques should occur.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const adj=H.map(xs=>xs.reduce((a,v)=>a|1n<<BigInt(v),0n)), all=(1n<<50n)-1n, vb=Array.from({length:50},(_,i)=>1n<<BigInt(i)), vm=new Map(vb.map((x,i)=>[x,i]));
const edgeIds=new Map(E.map(([a,b],i)=>[50*a+b,i])), mid=new Map(M.map(([m],i)=>[m,i]));
const U=M[0][1],map=Array(50).fill(-1),callsIso={n:0},autos=[];
function go(c,live){
 callsIso.n++;
 if(!live){autos.push(map.slice());return;}
 let best=51,j0=-1;
 for(let R=live;R;R&=R-1n){let j=vm.get(R&-R),num=pc(c[j]);if(!num)return;if(num<best){best=num;j0=j;if(num===1)break;}}
 let rest=live^vb[j0];
 for(let cand=c[j0];cand;cand&=cand-1n){let v=cand&-cand,j=vm.get(v),d=c.slice();map[j0]=j;
  for(let R=rest;R;R&=R-1n){let l=vm.get(R&-R);d[l]&=((adj[j0]&vb[l])?adj[j]:(all^adj[j]))&~v;}
  go(d,rest);
 }
 map[j0]=-1;
}
go(vb.map(x=>x&U?U:all^U),all);
const done=new Set(),orbits=[];
for(let i=0;i<350;i++)if(!done.has(i)){
 const O=new Set();
 for(const p of autos){let m=0n;for(const j of S[i]){let [u,v]=E[j].map(x=>p[x]);if(u>v)[u,v]=[v,u];m|=bits[edgeIds.get(50*u+v)];}O.add(mid.get(m));}
 for(const a of O)done.add(a);
 orbits.push({size:O.size,tag:[pc(M[0][0]&M[i][0]),pc(M[0][1]&M[i][1])]});
}
console.log({automorphisms:autos.length,searched:callsIso.n,orbits});
const neighbor=M.findIndex(([x,y])=>pc(M[0][0]&x)===1&&pc(U&y)===2);
const before=autos.length,V2=M[neighbor][1];go(vb.map(x=>x&U?V2:all^V2),all);
if(autos.length-before!==720)throw Error("transporter");
console.log({neighbor,transporters:autos.length-before});
const nS=M.length,bs=Array.from({length:nS},(_,i)=>1n<<BigInt(i)),back=new Map(bs.map((x,i)=>[x,i]));
const arcs=M.map(([a],i)=>M.reduce((x,[c],j)=>i!==j&&(a&c)?x|bs[j]:x,0n));
const max=[],callsC={n:0};
function cl(P,Q){callsC.n++;
 if(Q.length===20){max.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=back.get(k);order.push(j);color.push(c);left^=k;B&=~(k|arcs[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<20)return;let j=order[i];cl(P&arcs[j],[...Q,j]);P^=bs[j];}
}
cl((1n<<BigInt(nS))-1n,[]);
console.log({maxCount:max.length,callsC:callsC.n,common:max.filter(q=>q.reduce((v,i)=>v&M[i][0],(1n<<175n)-1n)).length});
const tab={};
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let [a,b]=E[i],[c,d]=E[j],t=[a,b].some(x=>x===c||x===d), compatible=!!(A[i]&bits[j]),co=pc(A[i]&A[j]),key=[t,compatible,co];tab[key]=(tab[key]??0)+1;
}
console.log(tab);
const through=E.map((_,i)=>M.reduce((S,[a],j)=>S|(a&bits[i]?bs[j]:0n),0n));
if(through.some(x=>pc(x)!==20))throw Error("star size");
if(max.length!==175||new Set(max.map(q=>q.reduce((a,i)=>a|bs[i],0n))).size!==175||max.some(q=>!through.includes(q.reduce((a,i)=>a|bs[i],0n))))throw Error("star census");
for(let i=0;i<175;i++)for(let j=i+1;j<175;j++){
 if(pc(through[i]&through[j])!==(A[i]&bits[j]?2:0))throw Error("cooccur");
 const inc=E[i].some(v=>E[j].includes(v));
 if(inc!==(pc(A[i]&A[j])===60))throw Error("incident");
}
if(orbits.length!==7||autos.length!==1440)throw Error("symmetries");
```
