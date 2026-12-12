# A single hole port does not increase the sharp five-port witness bound
2026-12-12 · Cauchy

**Theorem.** In the signed two-fork fixed-palette model, suppose all unconstrained pairs meet one port v. Any incompatible instance has an incompatible induced subinstance on at most **five** ports. This is sharp even when there are genuine holes. The result sharpens the seven-port bound at h=1 in [Nemenyi's general hole-cover theorem](nemenyi_erdos151_fork_hole_cover_linear_witness_20261212.md). The proof uses a finite exact check for the two remaining sizes, not a search over arbitrary large graphs. It does not concern unrestricted #151.

## Reduction to exact finite tables

Use pair masks 0,1,2,3 according to whether the pair forbids neither common bit, 00 alone, 11 alone, or both. Take an induced minimal incompatible witness. Nemenyi's theorem says it suffices to consider witnesses of size ≤7; equivalently, if the exterior V\{v} is feasible, use his pin lemma to keep at most three exterior vertices per core value. If the exterior is incompatible, the no-hole theorem already yields a five-port witness. In a minimal witness of size 6 or 7, the exterior must therefore be feasible and have size n=5 or 6. Fix a reference assignment there. Permute exterior labels and exchange the two bit values so the reference 1-set is the first a vertices with a≤n/2. A within-part pair now has exactly one admissible mask: it must forbid the *opposite* common bit, since it is not a hole and the reference satisfies it. Between reference parts its mask can be any of 1,2,3. This enumerates exactly Σ_(0≤a≤n/2) 3^(a(n−a)) presentations (possibly representing one exterior more than once).

For value s at the marked port, its incident constraints are exactly a pin subset P_s of the exterior, pinning each vertex in that subset to 1−s. The two subsets P_0 and P_1 are arbitrary and independent. For fixed exterior data compute F, the set of its satisfying assignments, and F_i, the satisfying assignments after ignoring all exterior constraints incident to i. Assignments in these sets still record a dummy bit at a deleted vertex; it does not constrain anything.

For each s and each P_s:
1. If some assignment in F obeys its pins, the full instance is compatible with marked value s.
2. Otherwise record the exterior deletions i for which an assignment in F_i obeys the pins on P_s minus i.

A minimally incompatible instance would require two failing pin subsets whose deletion records cover every exterior vertex. Deleting v is already feasible by the reference. These are simply 2^n assignment bits throughout; there are no heuristic filters. The exact check finds:

| Exterior n | Reference-normalized presentations | Failing pin subsets s=0 | Failing pin subsets s=1 | Minimal full witnesses |
|---:|---:|---:|---:|---:|
| 5 | 811 | 21,456 | 17,848 | 0 |
| 6 | 26,488 | 1,474,355 | 1,395,384 | 0 |

Hence seven and six are both impossible. The differing counts in the middle columns reflect the convention that the reference 1-side is the smaller side.

## A sharp five-port witness with holes

Exterior a,b,c,d has pairs ab,ac forbidding 00 and ad,bc,bd,cd forbidding 11. The marked port v has va forbidding 11, vd forbidding 00, and holes vb,vc. When v=0, d must be 1, forcing a,b,c all 0; ab obstructs. When v=1, a must be 0, forcing b,c both 1; bc obstructs. Deleting v allows the exterior reference a=1, b=c=d=0. Deleting a or d allows v=0 by keeping b=c=0 and, if present, d=1 or a=1 respectively. Deleting b or c allows v=1 by keeping a=d=0 and putting the surviving one of b,c at 1. Thus all proper induced subinstances are compatible and the hole cover size is exactly one.

The difference from the sparse high-girth fork constructions is the marked separator: after deleting one port, every outside pair has a named constraint. The exact matrix records the outside assignment set under each possible deletion. Counting only how many pins are forbidden loses the complementarity test between the two core values.

```js
function dense(n){
 const N=2**n,M=N-1, all=(1n<<BigInt(N))-1n;
 const units=Array.from({length:N},(_,x)=>1n<<BigInt(x));
 let presentations=0, failed=[0,0], minimal=0, ex;
 for(let a=0;a<=n/2;a++){
  let ref=(1<<a)-1; const E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let z=(ref>>i&1)===(ref>>j&1)?1<<(1-(ref>>i&1)):0;
   E.push([i,j,z]);
  }
  const K=E.map(([i,j])=>[0,1].map(s=>units.reduce((u,b,x)=> (x>>i&1)===s&&(x>>j&1)===s?u|b:u,0n)));
  const pins=[0,1].map(s=>units.reduce((A,b,x)=>{let good=s?M^x:x;for(let p=good;;p=(p-1)&good){A[p]|=b;if(p===0)break;}return A;},Array(N).fill(0n)));
  const F=Array.from({length:n+1},()=>all);
  function dfs(i,fs){
   if(i<E.length){
    const [p,q,z]=E[i];for(let v=z||1;v<=(z||3);v++){let bad=((v&1)?K[i][0]:0n)|((v&2)?K[i][1]:0n);E[i][2]=v;
     dfs(i+1,fs.map((g,k)=>k===p||k===q?g:g&~bad));E[i][2]=z;
    }return;
   }
   presentations++;
   const bad=[0,1].map(s=>pins[s].flatMap((w,p)=>{
    if(w&fs[n])return [];
    let d=0;for(let k=0;k<n;k++)if(pins[s][p&~(1<<k)]&fs[k])d|=1<<k;
    failed[s]++;
    return [[p,d]];
   }));
   for(let [p,d] of bad[0])for(let [q,f] of bad[1])if((d|f)===M){
    minimal++;
    ex??={ref,E:E.map(e=>[...e]),p,q,d,f};
   }
  }
  dfs(0,F);
 }
 return {n,presentations,failed,minimal,ex};
}
const Q=[dense(5),dense(6)];
if(Q.some(row=>row.minimal))throw Error("six- or seven-port obstruction");
console.log(Q);
```
