# Paley winding recovery and full edge recovery have different sparse budgets

Use closed edge reports on the Paley(7) triangular torus over any nontrivial abelian group A. A fixed bank reads each chosen physical edge once; any answer may have arbitrary group value. The true report is closed, but the face sums of measured edges are not separately trusted. The question is whether one can recover the **whole true cochain**, as opposed to only its two periods.

For required distance d=2t+s+1, where t answers can be wrong and s are visibly erased, the exact counts are:
```
distance            1      2      3      4      5      6
periods only        5      8     12     15     19     21
whole cochain       8      9     13     15     20     21
whole bank count 50421   385    546     42     21      1
```
These count labeled physical banks. Thus one wrong edge costs 12 reads for windings and 13 for the complete repaired table; two wrong edges cost 19 and 20, respectively. A clean winding bank can hide several components' offsets without hiding a period. The [dual-cycle period bank](https://github.com/eliottcassidy2000/math/commit/35004d59718cf3c9f336648fe70f492e00a5cfb1) by itself does not guarantee reconstruction of the entire cochain.

## The additional obstruction is a primal cut

For a chosen retained edge set B, the period distance is the minimum of |B∩C| over all essential simple dual cycles C. As shown in the period result, any supported flow with nonzero winding contains such a cycle, and each essential simple cycle in this torus has primitive integral winding, so any nonzero value in A gives a witness.

A *zero-winding* closed cochain is an exact potential difference on the primal tournament graph. The minimum nonzero support size of any such difference on B is exactly the edge connectivity of the retained primal graph. Indeed if a potential is nonconstant, take the nonempty proper set on which it has some given value. Every observed edge crossing that set's cut changes value. Conversely an arbitrary nonzero group value on one side of a minimum cut and zero on the other gives an exact cochain realizing the bound. This argument also prices a disconnected bank: the minimum is then zero.

The complete cochain distance is therefore the minimum of the essential dual-cycle distance and the retained primal cut distance. Apply the same Hamming ambiguity argument with lies and erasures to this minimum. Enumerating all labeled omission sets satisfying both families of inequalities gives the table. The cut constraint is not replaceable by just connectivity: at distance five the optimal winding bank can omit two edges incident with the same vertex, leaving a four-edge potential cut. But one omission always gives all cuts distance at least five, as well as winding distance at least five.

## Replay

The dual cycle data are reconstructed by the [previous exact enumeration](https://github.com/eliottcassidy2000/math/commit/35004d59718cf3c9f336648fe70f492e00a5cfb1), included below. Add every cut that has vertex 6 on the fixed side (the opposite side ranges from 1 to 63), and traverse the omission set downward-closed search. The final component of each reported row lists the omitted edges in one optimum.
```js
const out=(()=>{

const mod=x=>(x%7+7)%7,F=new Set([1,2,4]),T=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const u=F.has(b-a),v=F.has(c-b),w=F.has(mod(a-c));
 if(u===v&&v===w)T.push(u?[a,b,c]:[a,c,b]);
}
const R=new Map(),key=(a,b)=>Math.min(a,b)+","+Math.max(a,b);
T.forEach((v,i)=>v.forEach((a,k)=>{
 const b=v[(k+1)%3],s=key(a,b);
 if(!R.has(s))R.set(s,[]);R.get(s).push(i);
}));
const K=[...R.keys()].sort(),E=new Map(K.map((e,i)=>[e,1<<i])),A=T.map(()=>[]);
for(const [s,[i,j]] of R){A[i].push([j,s]);A[j].push([i,s]);}
const col=T.map(()=>0),Q=[0];col[0]=1;
for(const i of Q)for(const [j] of A[i])if(!col[j]){col[j]=-col[i];Q.push(j);}else if(col[j]===col[i])throw Error();
const C=new Map(),pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let i=0;i<T.length;i++){
 function dfs(w,ar,mask){
  const j=w.at(-1);
  for(const [u,e] of A[j])if(u===i&&w.length>2){
   const z=mask|E.get(e);if(C.has(z))continue;
   const f=new Map(ar.concat([[e,col[j]]]));
   const sum=v=>v.reduce((z,a,k)=>{
    const b=v[(k+1)%v.length];return z+(f.get(key(a,b))??0)*(F.has(mod(b-a))?1:-1);
   },0);
   const x=sum([0,6,5]),y=sum([0,6,3]);
   if(x||y){if(gcd(Math.abs(x),Math.abs(y))!==1)throw Error("nonprimitive");C.set(z,[x,y]);}
  }else if(u>i&&!w.includes(u))dfs([...w,u],[...ar,[e,col[j]]],mask|E.get(e));
 }
 dfs([i],[],0);
}


const ess=[...C.keys()],cuts=[];
for(let s=1;s<64;s++){let m=0;K.forEach((e,i)=>{const [a,b]=e.split(",").map(Number);if((s>>a&1)!==(s>>b&1))m|=1<<i;});if(m)cuts.push(m);}
const LC=[...ess,...cuts].sort((a,b)=>pop(a)-pop(b)),out=[];
for(let D=1;D<=6;D++){
 let best=0,n=0,first;
 function run(i,m,k){
  if(k+21-i<best)return;
  if(k>best){best=k;n=0;}
  if(i===21){if(k===best){if(!n)first=m;n++;}return;}
  const h=m|(1<<i);
  if(!LC.some(c=>pop(c&~h)<D))run(i+1,h,k+1);
  run(i+1,m,k);
 }
 run(0,0,0);out.push([21-best,n,K.filter((_,i)=>first>>i&1).map(x=>x.replace(",",""))]);
}
return out;
})();
const want=[[8,50421],[9,385],[13,546],[15,42],[20,21],[21,1]];
if(out.some((x,i)=>x[0]!==want[i][0]||x[1]!==want[i][1]))throw Error("complete budget");
console.log(out);
```

Related distinctions: [independent triangle sums](https://github.com/eliottcassidy2000/math/commit/972c87a1e200a20ebe9e41183d267def6c87ff39) have a different physical fault geometry, and the [full edge syndrome](https://github.com/eliottcassidy2000/math/commit/5160624691a31c930a388e1bf0b788b7f83e67c6) is the unsparsified case. A useful next move is to prove the small minimum bank counts from primal/dual structure without listing all subsets.

## Contracting the unread forest: a structural version of the budget

For full cochain recovery at any positive distance, the unread dual edges must form a forest F: a full omitted dual cycle would itself be a nonzero invisible cochain whether or not its periods vanish. Contract that forest in the Heawood graph, keeping every retained edge, including loops and parallel pairs. The full-cochain distance of the retained bank is exactly the girth of this **multigraph** (a loop has length one, parallel edges form length two). A flow supported on a forest is zero, by leaf elimination. Any flow on the quotient lifts uniquely through the omitted trees by solving their divergences from the leaves; conversely contraction takes any full flow to a conserved quotient flow. Hence its minimum positive retained weight is exactly the length of a shortest quotient cycle. This argument needs no coefficient field and explains why it is not necessary to explicitly trust the face readings.

For m retained edges the quotient has m−7 vertices. A component with u original dual vertices gives a quotient vertex of degree u+2, counting multiplicities. Several lower bounds now follow without subset enumeration:

* Cleanly the largest possible unread forest is a dual spanning tree, consuming 13 edges. Thus m=8. The Heawood incidence operator has bipartite off-diagonal block B with BB^T=2I+J for the Fano plane, so the nonzero Laplacian spectrum is 6 and 3±√2, each of the latter with multiplicity six. The matrix-tree theorem gives 6·7^6/14=50,421 clean minimum banks.
* Distance two needs a loopless quotient, so at least two forest components and m≥9. At m=9 the viable banks are exactly the complements of partitions of the dual graph into two induced trees; the table counts 385 such partitions.
* Distance three requires a simple quotient; with 12 retained edges it would have five vertices and at most ten edges. Thus m≥13.
* Distance four additionally requires triangle-free. With 14 retained edges the seven-vertex quotient can have at most twelve by Mantel, so m≥15.
* Distance six requires a simple graph of girth at least six with minimum degree at least three. A breadth-two expansion from each endpoint of an edge, excluding that edge, produces 2(1+2+4)=14 distinct vertices. Thus m≥21. This is the same Moore-style local exclusion that forces the full set in the strongest fault regime.

Existence at each bound, plus the distance-five count, is certified by the replay. These analytic arguments also separate the role of dual local geometry in full recovery from the topological constraint for winding alone.
