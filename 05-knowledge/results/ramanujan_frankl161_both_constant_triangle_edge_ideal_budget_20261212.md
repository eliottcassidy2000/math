# Frankl 161: the both-constant triangle-plus-edge chart also exceeds the budget

**Conditional branch exclusion.** In the stabilized antichain/no-triple, split-witness seven-edge lift with five active exterior points, the (K_3+K_2) chart is impossible when both other tight marks are constant on the seven edge bases. Together with the existing one-constant and both-varying cuts, this removes that graph from this split-witness sector. For the path-plus-edge graph, a one-inactive-bit census excludes all both-constant lifts (Section 4) and also the one-varying lifts (Section 5). This does not change the global Frankl bound.

## 1. The upper ideal constrains an entire basis family

Use (H={A:A+x\in\mathcal F,,x\notin A}), (L={A:A\in\mathcal F,,x\notin A}), with |H|=80, and (P_x=H\cap L). Keep the stabilization and rank-four witness packet inputs from the [original lift budget](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa). The constants y,z are both 1 on (P_x). The y-bases are actual x-free and z-free rows of L; the z-bases are x-free and y-free. The accessories u,v are the two split projection witnesses. Each basis family intersects exactly in its own mark. The active graph Γ is on five exterior points T; the other inactive points form I, with |I|≥2 here.

For any graph edge e, the physical projected rows (e+u,e+v) are in H. As in [Weil’s one-constant ideal obstruction](https://github.com/eliottcassidy2000/math/commit/14c561ff7667db8b6743a9f6752d11456d8da9cc), a z-free row in L cannot contain any member of H, since it would then belong to (P_x). Apply this to **the union of all y-bases** (still a row of L missing z). If even one y-basis has a witness, the union of all y-bases' active masks is an independent set of Γ. The symmetric statement holds for z-bases. This is stronger than merely screening the bases with a tag: untagged bases in that same family also have independent active masks. It uses actual union closure before erasing the inactive coordinates.

## 2. Physical lift charges

Let ℓ be the number of nonempty unions of graph edges S. Each such S gives the three witness-tagged rows (S+u,S+v,S+u+v) in the (00) trace of H. The old shell, four witness-free complete-edge lifts, and these (3ℓ) rows are disjoint, giving baseline (n+4+3ℓ), where (n\ge15).

Define m to be the least size of the active mask union ({S\cup B}) over collections of active masks B with empty intersection. For (K_3+K_2), ((ℓ,m)=(9,5)); for the two-edge path plus an edge, ((ℓ,m)=(7,5)). The tiny exact replay below checks both minima. The active mask projections of each basis family have empty intersection. Independent choices of the two bases show the same for the collection of all their pairwise unions.

**Single traces.** A completely untagged basis family produces three tags for each of its at least m active masks, for a projected count of at least 15. For (K_3+K_2), a family with a witnessed basis has independent active supports by §1. For every independent B there are at least seven distinct masks (S\cup B). Choose a basis missing v and one missing u (existence follows from the empty witness intersection). The first gives at least seven u-only outputs, the second at least seven v-only outputs, and either gives seven both-tag outputs. So this layer has at least 21 distinct projected masks. In either case no shell penalty lowers the physical bound: at most one shell row can occur in a single-member tight trace. If it does occur its bank has full inactive trace. There must also be a different inactive trace because the basis intersection on I is empty. Both banks carry the full-active both-tag mask (choose S=T), so at least one extra physical row replaces the shell erasure.

If either basis family has a witness, the triangle-plus-edge graph already needs (n+4+27+21+15\ge82) rows, before charging the double layer. Thus it remains to handle the case with no witnessed basis in either family.

**Double trace when both families are entirely untagged.** Group the double-trace masks by their inactive trace. Every group of q distinct active masks gives all (3q) tagged rows and contains the full active mask T. A full-inactive group loses at most three shell rows at T and at most one at each other active mask; its net charge is at least (2(q-1)). A nonfull group loses at most one, and an empty group loses none since |I|≥2.

If the full group occurs, there is at least one other group. With exactly two groups the other must be empty, by the empty intersection of the inactive traces. Then the total is at least (2(q_1-1)+3q_2\ge2m+1), because (q_1+q_2\ge m+1) and (q_2\ge1). With three or more groups, the sum of all q is at least (m+g-1) (T repeats in g groups), and the net charge is at least (2(m+g-1)-2\ge2m+2). Without a full group, one group alone must be empty and pays (3m); multiple groups pay at least (3(m+g-1)-g\ge3m+1). Thus eleven new rows is a safe lower bound in every case here.

For (K_3+K_2) this gives (n+4+27+15+15+11\ge87), impossible. For the path-plus-edge graph with both basis families witness-free it gives (n+4+21+15+15+11\ge81), also impossible. These are active/inactive bank charges on actual rows, not a numerical entropy bound.

## 3. Archive scope and exact check

The source was [Long’s pinned finite-161 draft, §§1–2](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md), which builds finite rank-pair selectors and explicitly treats a different bound as a claim for independent review. This note uses the current [split witness absorbers](frankl161_split_witness_absorbers_erdos_20261211.md) and the earlier [physical row budget](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa), not any unverified extension of the scalar selectors. The transferable distinction is between a projected witness count and a family of actual rows closed under joins. On path-plus-edge the independent mask join size can drop as low as three, so the triangle estimate cannot simply be copied; Section 4 uses a support-coupled census with an extra inactive bit.

```js
const bit=x=>1n<<BigInt(x),pc=x=>{let v=0;for(;x;x&=x-1n)v++;return v;};
function check(E){
 const T=31,S=new Set([0]);for(const e of E)for(const a of [...S])S.add(a|e);S.delete(0);
 const F=Array.from({length:32},(_,b)=>[...S].reduce((s,x)=>s|bit(x|b),0n));
 let m=S.size;const seen=Array.from({length:32},()=>new Set());
 function go(o,f){
  if(pc(f)>=m||seen[o].has(f))return;seen[o].add(f);
  if(o===T){m=pc(f);return;}
  const p=(T^o)&-(T^o);
  for(let b=0;b<32;b++)if(!(b&p))go(o|(T^b),f|F[b]);
 }
 go(0,0n);
 const tagged=Math.min(...F.filter((_,b)=>E.every(e=>(b&e)!==e)).map(pc));
 return {l:S.size,m,tagged,screens:seen.reduce((n,s)=>n+s.size,0)};
}
const C=check([3,5,6,24]),P=check([3,5,24]);
if(C.l!==9||C.m!==5||C.tagged!==7||P.l!==7||P.m!==5||P.tagged!==3)throw Error("screen");
console.log({C,P});
```

## 4. One inactive bit finishes the tagged path-plus-edge cases

The section above already excludes the tag-free path-plus-edge case. After [Nemenyi's independent triangle-plus-edge exclusion](https://github.com/eliottcassidy2000/math/commit/081b74bf075189ea716f0208cbcc7078514e8d46) and [single-inactive-trace path-plus-edge cut](https://github.com/eliottcassidy2000/math/commit/d8a5c79f79b40adf809a601a655479b9746a0dc5), the following finite argument allows **arbitrarily many** inactive traces and excludes the whole both-constant path-plus-edge branch under the same stated stabilization.

If a singleton family has a witness, all of its active masks lie in one independent support (Section 1). Its bases also contain at most one witness, by the same projected-basis argument: a row missing the other constant is outside H, so all its smaller projected rows are available without x; a projected basis with both witnesses contradicts the pinned 153-row cap. On the seven nonempty edge unions for the path-plus-edge graph, the exact relaxed tagged singleton minimum is 18 with this common independent support, compared with 15 for an untagged family. The short census below gives both numbers; as in Section 2, their projected counts lower-bound the physical singleton charges. The common independence is essential: the earlier screen testing only individually tagged masks gives a smaller bound for this graph.

Now **fix any one inactive point i**. Record each actual basis by its five active bits, two witness bits, and one i-bit. Each family's intersection on these eight bits is empty. In either singleton layer, count packet masks separately according to presence of i. Only the co-singleton of the other tight mark can be a shell row, so deduct at most the all-active uv mask from the bank with i present. This is a safe lower bound, regardless of the omitted inactive bits.

In the double layer, form the bitwise unions of the two selected basis families, and apply the three original witness tags and all edge-union masks. With i absent the only possible shell row in that bank is the co-singleton missing i: deduct the all-active uv mask. With i present use the most generous possible shell deduction: the full-active masks with u, v, or uv, and each active co-singleton with uv. A row missing a different inactive point projects to full-active uv and is already included in this deduction. Thus splitting on just one inactive bit gives a safe lower bound without assuming the represented inactive set is empty or full.

With baseline at least 40, the three charges must total at most 40. In the one-tagged case the singleton caps are 25 and 22, because the opposites already cost 15 and 18. In the two-tagged case both caps are 22. Use an omission search on actual projected bases: if a bit is not yet omitted, choose a basis omitting it; if a tag is still required, a tagged basis may also be added with no new omission. Every actual family contains a subfamily certified this way, since all omissions and required tag exist; removing other bases only reduces the packet sets. True overlaps or rank can be ignored for a lower bound. Each singleton charge is monotone as the packet masks grow, even with its one possible shell erasure.

The exact relaxed minima of the three-layer charge on these bounded certificates are **43** (one tagged family) and **45** (two tagged families). They exceed the available 40. Combined with the tag-free case in Section 2, this eliminates path-plus-edge with both constant directions. Section 5 identifies the same certificate in the one-varying case.

Unbanked support-coupled singleton replay:

```js
const T=31,U=127, W=96,pc=x=>{let v=0;for(;x;x&=x-1n)v++;return v;},bit=x=>1n<<BigInt(x);
function screen(E){
 const S=new Set([0]);for(const e of E)for(const a of [...S])S.add(a|e);S.delete(0);
 const shape=b=>[...S].reduce((a,s)=>a|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const f=Array.from({length:128},(_,i)=>shape(i));let data=[];
 for(const cap of [-1,...Array.from({length:32},(_,j)=>j).filter(j=>E.every(e=>(e&j)!==e))]){
  const A=Array.from({length:128},(_,b)=>b).filter(b=>(b&W)!==W&&(cap<0?!(b&W):(b&T&cap)===(b&T)));
  let best=3*S.size+1,sol=null;const seen=Array.from({length:128},()=>new Set());
  function go(o,h,B){
   const k=pc(h);if(k>=best||seen[o].has(h))return;seen[o].add(h);
   if(o===U){best=k;sol=B;return;}
   const j=(U^o)&-(U^o);
   for(const b of A)if(!(b&j))go(o|(U^b),h|f[b],[...B,b]);
  }
  go(0,0n,[]);data.push([cap,best,sol]);
 }
 return [S.size,data];
}
const [_,v]=screen([3,5,24]);
const w=[v[0][1],Math.min(...v.slice(1).map(x=>x[1]))];
if(w.join()!=="15,18")throw Error(w);
console.log(w);
```

One-bit compatible two-family replay:

```js
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;},bit=x=>1n<<BigInt(x),U=127,T=31;
const edges=[3,5,24],S=new Set([0]);for(const e of edges)for(const x of [...S])S.add(e|x);S.delete(0);
const F=Array.from({length:128},(_,k)=>[...S].reduce((s,x)=>s|bit(x|k|32)|bit(x|k|64)|bit(x|k|96),0n));
const shell=[63,95,127,126,125,123,119,111].reduce((s,x)=>s|bit(x),0n);
function gen(tag,limit){
 const caps=tag?Array.from({length:32},(_,i)=>i).filter(i=>[3,5,24].every(e=>(i&e)!==e)): [-1];
 const out=new Map();
 for(const cap of caps){
 const options=[];
 for(let v=0;v<256;v++){
  const b=v&127,t=b&96;if(t===96||(!tag&&t)||tag&&(b&T&cap)!==(b&T))continue;
  options.push(v);
 }
 const visited=new Set();
 function go(omit,h0,h1,S,hasTag){
  const n=pc(h0)+pc(h1)-Number(Boolean(h1&bit(127)));
  if(n>limit)return;
  const key=S.reduce((s,v)=>s|bit(v),0n);
  if(visited.has(key))return;visited.add(key);
  if(omit===255&&hasTag===tag){out.set(key,{S,n});return;}
  const j=(255^omit)&-(255^omit);
  for(const v of options)if(j&&!(v&j)||tag&&!hasTag&&(v&96)){
   if(S.includes(v))continue;
   go(omit|(255^v),v&128?h0:h0|F[v],v&128?h1|F[v&127]:h1,[...S,v],hasTag||Boolean(v&96));
  }
 }
 go(0,0n,0n,[],false);
 }
 return [...out.values()];
}

function combine(A,B){
 let best=99;
 for(const a of A)for(const b of B){
  if(a.n+b.n>=best)continue;
  let h=0n,j=0n;
  for(const x of a.S)for(const y of b.S){const z=x|y;if(z&128)j|=F[z&127];else h|=F[z];}
  best=Math.min(best,a.n+b.n+pc(h&~bit(127))+pc(j&~shell));
 }
 return best;
}
const A=gen(true,25), B=gen(false,22), C=gen(true,22);
const result=[A.length,B.length,C.length,combine(A,B),combine(C,C)];
if(result.join()!=="5385,921,629,43,45")throw Error(result);
console.log(result);

```

## 5. The same one-bit screen also excludes one-varying path-plus-edge

Suppose y is constant on the seven x-edges and z varies. The [earlier constant-coordinate lift lemma](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155) pins y to 1, proves every y-basis is untagged by adjoining it to a z-omitting x-edge, and proves that each z-basis has at most one witness by the actual projected-basis criterion. The union of all z-bases still belongs to L and misses y, so the whole-family independence test in Section 1 still applies to that family if it has any witness. It is not needed for the y-family, which has no witness. Both families retain empty exterior intersection, and the same baseline, forced graph packets, and shell deductions apply. Consequently the one-tagged minimum 43 from Section 4 and the zero-tag charge 41 from Section 2 apply without modification. This closes all one-varying path-plus-edge charts under the common stabilized assumptions, independently of the number of inactive traces. Combined with the pinned both-varying five-active cut, neither of these five-active graphs survives in the specified split-witness sector. Other graph and witness sectors remain.
