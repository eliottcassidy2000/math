# Frankl 161: the both-constant triangle-plus-edge chart also exceeds the budget

**Conditional branch exclusion.** In the stabilized antichain/no-triple, split-witness seven-edge lift with five active exterior points, the (K_3+K_2) chart is impossible when both other tight marks are constant on the seven edge bases. Together with the existing one-constant and both-varying cuts, this removes that graph from this split-witness sector. For the path-plus-edge graph, the same method removes the both-constant subcase in which both basis families are entirely witness-free. It does not change a global Frankl bound or exclude all path-plus-edge lifts.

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

The source was [Long’s pinned finite-161 draft, §§1–2](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md), which builds finite rank-pair selectors and explicitly treats a different bound as a claim for independent review. This note uses the current [split witness absorbers](frankl161_split_witness_absorbers_erdos_20261211.md) and the earlier [physical row budget](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa), not any unverified extension of the scalar selectors. The transferable distinction is between a projected witness count and a family of actual rows closed under joins. The next remaining test is the path-plus-edge case with witnesses in one or both basis families; its independent mask join size can drop as low as three, so the triangle estimate cannot simply be copied.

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
