# From the three-bit Collatz band to two-lie Petersen detection

The [exact Collatz crop](https://github.com/eliottcassidy2000/math/blob/6a13eddb5d3fb4014bb92bb97905c13f96a72423/research/collatz-hidden-merger-scale-three-bit-error-threshold.md) gives distance three from the baseline in each named band. An edge model with exactly the same local signature is the binary cycle space of a triangle: zero or the three edges. The first degree-three diameter-two Moore graph, Petersen, gives a nontrivial test of raising three to five. Read named edges without rereading; the hidden edge set is even at every vertex. Ask only whether it is empty, not which cycle or set of cycles occurred. This model does not posit new Collatz observables.

Use the archive's [Petersen/hemi-icosahedral dual](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md). Its triangulated projective-plane realization has primal graph K6. Dual boundaries are exactly primal cuts, of dimension five; the full dual cycle space has dimension six. Thus the nonzero alternatives separate into 31 nonzero boundaries and 32 representatives of the nontrivial mod-two homology class.

| Promised nonzero alternatives | Count | Weight 5 | One lie: zero-path / adaptive / fixed | Two lies: zero-path / adaptive / fixed |
|---|---:|---:|---:|---:|
| any even subgraph | 63 | 12 | 7 / 9 / 10 | 10 / 13 / 15 |
| nonzero boundary only | 31 | 6 | 6 / 8 / 9 | 9 / 12 / 15 |
| nontrivial homology class only | 32 | 6 | 6 / 8 / 9 | 9 / 12 / 15 |

In the two-lie case, each homology promise saves one adaptive read but no fixed read. Both classes have the same minimum weight and a proven equal adaptive bill, so this saving comes from knowing the class, not selecting a class of heavier alternatives. The zero-path obstruction alone misses three reads in all three two-lie models. Either family of six pentagons covers all 15 edges: this also follows by the direct replay below. Dropping any edge from the fixed two-lie bank therefore leaves a weight-five word at distance at most four from zero.

For the full space and two lies the ten-edge zero-path bound has a short geometric proof. Unread edges must form a forest; after contracting that forest there can be no loop or parallel edge, because either would lift to an even subgraph with at most two observed edges. If u edges are unread this simple quotient has 10−u vertices and 15−u edges, forcing u≤5. Equality is possible by leaving the five spokes in the usual two-pentagon drawing of Petersen unread: the two pentagon rims project to the ten distinct edges of K5, whose cycles have at least three edges. This argument is about the all-zero path only.

## Exact replay

On mask S, the reported ones Y are consistent with null iff |Y|≤e. The nonzero family is possible iff some word c has distance |(c & S) xor Y|≤e. If both survive, test each unqueried edge; the minimax decision exists at depth k iff one edge leaves winning states at depth k−1 for both answers. Thus inducting on k proves both the lower and upper bounds. The fixed rule uses pairwise distance between null and the opposite label only (not between two nonzero words).

```js
const v=[], face=["356","245","126","134","146","234","125","135","236","456"]
  .map(s=>[...s].reduce((a,b)=>a|(1<<(Number(b)-1)),0));
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)v.push((1<<i)|(1<<j));
const E=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
  if(!(v[i]&v[j]))E.push([i,j,face[i]&face[j]]);
const pc=new Uint8Array(32768), C=[], B=new Set();
for(let a=0;a<32;a++) B.add(E.reduce((s,[,,m],i)=>
  s|((m&a)&&((m&a)!==m)?1<<i:0),0));
for(let c=1;c<32768;c++){
  pc[c]=pc[c>>1]+(c&1);
  let b=0; E.forEach(([i,j],k)=>{if(c>>k&1)b^=(1<<i)|(1<<j)});
  if(!b) C.push(c);
}
function budgets(A,e){
  const memo=new Map;
  function win(s,y,k){
    if(pc[y]>e || !A.some(c=>pc[(c&s)^y]<=e))return true;
    if(!k)return false;
    const key=16*(s+32768*y)+k;
    if(memo.has(key))return memo.get(key);
    let z=false;
    for(let i=0;i<15;i++){
      const q=1<<i;
      if(!(s&q)&&win(s|q,y,k-1)&&win(s|q,y|q,k-1)){z=true;break;}
    }
    memo.set(key,z);return z;
  }
  let zero=16,fixed=16,adaptive=1;
  for(let s=1;s<32768;s++){
    if(pc[s]<zero && A.every(c=>pc[c&s]>e))zero=pc[s];
    if(pc[s]<fixed && A.every(c=>pc[c&s]>2*e))fixed=pc[s];
  }
  while(!win(0,0,adaptive))adaptive++;
  return [zero,adaptive,fixed];
}
for(const A of [C,C.filter(c=>B.has(c)),C.filter(c=>!B.has(c))])
  console.log(A.length,A.filter(c=>pc[c]===5).length,
    budgets(A,1),budgets(A,2));
```
