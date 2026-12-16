# Three eight-vertex class components cannot sit in the norm-120 single-32 packet

The single-32 [marked quotient census](https://github.com/eliottcassidy2000/math/blob/ecfc53da4fffe093714765493e2545086c7070e1/research/moore57-norm120-single32-class-component-signatures.md) leaves class signature 4+8+8+8 among six possibilities. **This signature is impossible at the binary level.** Each of the three size-eight word-deficiency components would be a cubic graph W with the adjacency list in the replay below. Their shared size-32 letter component would have to admit three jointly compatible covers of W. Each pairwise projected cover is locally legal and uniquely determined, but it has four connected components of size eight, not one connected component of size 32. The triple compatibility check also fails.

The premises are conditional on the hypothetical Moore graph and its norm-120 integral −8 support; the conclusion only excludes this marked chart.

## The input contacts: two different 8-by-8 types

By the [binary 16-column screen](https://github.com/eliottcassidy2000/math/blob/35d1ccdca8816a6530150e441665dbfe87c71829/research/heraclitus_moore57-norm120-single32-excludes-class16.md), each word component of order eight has two size-eight class contacts. Relabeling its cubic graph to the canonical W gives one unique cubic deficiency graph on its sixteen projected columns, hence an unordered fixed pair of eight-column matrices. In one matrix the pairs of source vertices in its columns form an 8-cycle (type A); in the other they form two 4-cycles (type B). Their target class graphs are each isomorphic to W.

A nonzero 8-by-8 contact block is a bipartite 2-regular graph. A component with 2l vertices projects on either shore to a cycle of length l, so its type A or B is the same seen from either shore. The diagram of which three word components meet which three class components is a six-cycle (simple two-regular on three vertices per shore). Each row and each column has both types, by the same local screen applied to the transposed incidence. Thus the types alternate around this six-cycle. At the shared class of each pair of word components, use type A from the first component and B from the next; reversing the order handles the other overall orientation. Independent relabeling of each word component puts its local pair exactly in the canonical form used below.

## The forced pair graph already excludes the case

In the single-32 packet, the binary incidence from each size-eight word component to the size-32 letter component is an exact covering map from the letter deficiency graph to W: in that block the column degree is one and the intertwiner says every letter vertex sees its three neighbors mapped bijectively to the neighbors of its label. For any pair of word components every word pair needs exactly one common target neighbor. The only shared targets are their common size-eight class and the size-32 letters. Consequently align the two class graphs by one of their isomorphisms. The intended 32 paired letter labels are exactly those pairs of words that did not already meet in the shared class.

There are 16 such isomorphisms. For each one, the 32 paired labels have pairwise-disjoint common-target incidence as required, and at every paired label (a,b) there is **exactly one** allowable matching of the three W-neighbors of a to the three W-neighbors of b that stays within the paired-label relation. The matchings reciprocate, so this uniquely determines each proposed pair-cover graph. In all 16 alignments this graph is a disjoint union of **four connected components of order eight** (the replay checks this directly). Since both projections together are injective on the 32 distinct letter labels and use exactly the listed 32 pairs, the projection is an isomorphism of the letter graph onto the forced pair graph, not a nontrivial covering. This already excludes a connected order-32 letter component.

For an independent refinement, choose alignments for all three pairs. A possible letter vertex is a triple (a,b,c) whose three projections lie in the respective pair relations. Its neighbor over a specified adjacent (a',b') is forced: the b'-edge in the second pair cover gives c', and the third pair cover must close via the edge (c,a)–(c',a'). If this fails, the triple cannot occur. The optional triples have a symmetric proposed adjacency, with an absent required neighbor marked as a failure. A connected compatible 32-vertex cover would therefore be a whole 32-vertex component of this triple graph, free of absent-neighbor marks, and all three projections would be bijective on it.

Over all 16³=4096 alignments, exactly half yield even a component with no missing neighbor and injective projections. In those alignments **every such component has only eight vertices**. No connected 32-vertex letter component exists.

## Exact replay

Set `data` to the following canonical packet, or recover it from the unique `8,8` ledger in the previous paper. G gives W edges, H the lexicographically sorted edges of its complement, and the 16 integers are the two projected class cubic graphs in edge-index order:

```js
const data={"G":[[0,1],[0,2],[0,3],[1,4],[1,5],[2,4],[2,6],[3,5],[3,7],[4,7],[5,6],[6,7]],"H":[[0,4],[0,5],[0,6],[0,7],[1,2],[1,3],[1,6],[1,7],[2,3],[2,5],[2,7],[3,4],[3,6],[4,5],[4,6],[5,7]],"one":{"8,8":[1072,4144,896,2368,16387,32771,8712,10244,8204,2116,20481,648,33794,448,33808,20512]}};
function pair(data){
const G=data.G,H=data.H,C=data.one["8,8"],gn=Array.from({length:8},()=>[]);for(const[a,b]of G){gn[a].push(b);gn[b].push(a);}
const comps=[];const seen=new Set;
for(let i=0;i<16;i++)if(!seen.has(i)){const Q=[i];seen.add(i);for(let j=0;j<Q.length;j++)for(let k=0;k<16;k++)if((C[Q[j]]>>k&1)&&!seen.has(k)){seen.add(k);Q.push(k)}comps.push(Q);}
const [A,B]=comps,align=[];
function eq(p){if(p.length===8){align.push(p.slice());return;}for(let i=0;i<8;i++)if(!p.includes(i)&&p.every((u,j)=>((C[B[i]]>>B[u])&1)===((C[A[p.length]]>>A[j])&1)))eq([...p,i]);}eq([]);
const summary=[];const kept=[];
for(let z=0;z<align.length;z++){
 const p=align[z], X=Array.from({length:8},()=>Array(8).fill(0));
 for(let j=0;j<8;j++)for(const r of H[A[j]])for(const s of H[B[p[j]]])X[r][s]++;
 if(X.flat().some(x=>x>1)){summary.push("repeat");continue;}
 const W=[];for(let a=0;a<8;a++)for(let b=0;b<8;b++)if(!X[a][b])W.push([a,b]);
 const D=W.map(([a,b])=>{const list=[];for(const d of gn[b])for(const e of gn[b])if(e!==d){const f=gn[b].find(x=>x!==d&&x!==e);const R=[d,e,f].map((c,j)=>W.findIndex(([r,s])=>r===gn[a][j]&&s===c));if(R.every(i=>i>=0))list.push(R.reduce((r,i)=>r|1n<<BigInt(i),0n));}return list;});
 let n=0,sol=0,example;
 function solve(V){n++;for(;;){let more=false;for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){
 const A=V[i],B=V[j];if(!A.length||!B.length)return;const u=1n<<BigInt(j),v=1n<<BigInt(i);let a=0,b=0;
 for(const m of A)a|=m&u?2:1;for(const m of B)b|=m&v?2:1;const s=a&b;
 if(!s)return;if(s!==3){const x=A.filter(m=>(m&u?2:1)===s),y=B.filter(m=>(m&v?2:1)===s);if(x.length<A.length||y.length<B.length){V[i]=x;V[j]=y;more=true;}}
 }if(!more)break;}
 const i=V.findIndex(a=>a.length>1);if(i<0){sol++;example??=V.map(x=>x[0].toString());return;}for(const m of V[i]){const t=V.slice();t[i]=[m];solve(t);}
 }solve(D);
 summary.push([sol,n,D.reduce((s,x)=>s+x.length,0)]);if(sol)kept.push([z,W,example]);}
return {align,summary,kept};
}
const all=pair(data);
if(all.align.length!==16||all.kept.length!==16||
 all.summary.some(s=>String(s)!=="1,1,32"))throw Error("pair ledger");
for(const [z,W,Q] of all.kept){
 const seen=new Set(),sizes=[];
 for(let i=0;i<32;i++)if(!seen.has(i)){
  const P=[i];seen.add(i);
  for(let j=0;j<P.length;j++)for(let k=0;k<32;k++)
   if((BigInt(Q[P[j]])>>BigInt(k)&1n)&&!seen.has(k)){seen.add(k);P.push(k);}
  sizes.push(P.length);
 }
 if(String(sizes)!=="8,8,8,8")throw Error("pair connectivity");
}
function triple(in0){
const R=in0.map(([z,W,Q])=>{
 const uid=new Int8Array(64).fill(-1);W.forEach(([a,b],j)=>uid[8*a+b]=j);
 const adj=Q.map(s=>Array.from({length:32},(_,k)=>k).filter(k=>BigInt(s)>>BigInt(k)&1n));
 const byA=adj.map(ns=>{let m=new Map;for(const u of ns)m.set(W[u][0],u);return m;});
 return {W,uid,adj,byA};
});
const hist={},examples=[];let checked=0,non=0,output=0,max=0;
for(let i=0;i<R.length;i++)for(let j=0;j<R.length;j++)for(let k=0;k<R.length;k++){
 checked++;const [X,Y,Z]=[R[i],R[j],R[k]], T=[],uid=new Int16Array(512).fill(-1);
 for(const [p,[a,b]]of X.W.entries())for(let c=0;c<8;c++){
  const q=Y.uid[8*b+c],r=Z.uid[8*c+a];if(q<0||r<0)continue;uid[64*a+8*b+c]=T.length;T.push([a,b,c,p,q,r]);
 }
 const A=T.map(([a,b,c,p,q,r])=>X.adj[p].map(p1=>{
  const [v,w]=X.W[p1],q1=Y.byA[q].get(w);if(q1===undefined)return -1;
  const s=Y.W[q1][1],r1=Z.uid[8*s+v];return r1>=0&&Z.adj[r].includes(r1)?uid[64*v+8*w+s]:-1;
 }));
 const seen=new Set();let sizes=[],good=0;
 for(let s=0;s<T.length;s++)if(!seen.has(s)){
  let Q=[s],valid=true;seen.add(s);
  for(let t=0;t<Q.length;t++)for(const a of A[Q[t]])if(a<0)valid=false;else if(!seen.has(a)){seen.add(a);Q.push(a)}
  if(valid){
   const ok=[3,4,5].every(h=>new Set(Q.map(x=>T[x][h])).size===Q.length);
   if(ok){sizes.push(Q.length);max=Math.max(max,Q.length);if(Q.length===32)good++;}
  }
 }
 if(sizes.length)non++;
 sizes.sort((a,b)=>a-b);hist[sizes.join(",")]=(hist[sizes.join(",")]??0)+1;
 if(good){output+=good;if(examples.length<3)examples.push([i,j,k,good,sizes]);}
}
return {checked,non,output,max,hist,examples};
}
const out=triple(all.kept);
if(out.checked!==4096||out.non!==2048||out.max!==8||out.output!==0||
 Object.values(out.hist).sort((a,b)=>a-b).join()!=="512,512,512,512,2048")
 throw Error("triple cover");
console.log(out);
```

The result identifies where the quotient loses information: every pair of contacts passes the local neighbor-matching check, but even its uniquely assembled pair graph has the wrong component sizes, as does the full triple test. The independent [exclusion of 4+12+12](https://github.com/eliottcassidy2000/math/blob/997bcda54a450ef35a7138332c2daa17c0486a68/research/moore57-norm120-single32-excludes-4-12-12.md) handles a different signature. Along with the binary class-16 obstruction, the single-32 chart is now narrowed to 12+16, 4+24, and 28 at this stage. Neither these survivors nor the ambient Moore graph have been constructed.
