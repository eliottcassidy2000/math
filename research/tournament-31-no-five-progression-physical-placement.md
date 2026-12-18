# A noncyclic completion needs at least eight progressions

In the [named 930-triangle residual bank](./tournament-31-noncyclic-progression-lower-mod31.md), the distance inventory allows five arithmetic-progression triangles, but **none of those five-progression inventories can be placed**. Every additional Steiner sheet, even noncyclic, therefore needs **at least eight progression triangles**, since its count is 2 mod 3. This does not assert that an eight-progression sheet exists.

## A location-sensitive charge

Index an unordered physical pair uniquely as (d,s), meaning {s,s+d} mod 31 with 1≤d≤15. The index s marks the start of the short arc; it is lost in the ordinary distance aggregation. Work modulo Q=1127075101516813. Put g=65239112730078, and set the charge of (d,s) to h_d g^s with the weights h in the replay below. The verifications needed are only ring identities, not a primality claim about Q:

* g^31=1 and Σ_{s=0}^{30}g^s=0, so a physical Steiner sheet has total pair charge zero.
* Each of the named fifteen legal-orbit starters has charge zero. Translation by s multiplies the charge by g^s, so every physical legal triangle contributes zero.
* For each progression orbit, its distinct physical translates may carry different charges. This is exactly where the previous cyclic distance calculation was insufficient.

The modulus and root can be found from the determinant of the 15-by-15 **position** matrix whose (d,T) entry is t^s if legal starter T has a pair (d,s), otherwise zero. Evaluating the pair incidence on the translation character t=g gives a one-dimensional left nullspace, whose displayed weights are a certificate. The [index-279 distance seam](./tournament-31-named-residual-circulant-two-prime-seam.md) instead sets t=1 before doing any comparison, so it cannot see this charge.

## Complete short search, not a placement heuristic

By the previous quadratic distance charge, five progression triangles must use one of the 378 five-element orbit multisets with zero residue mod 31. Translate any one member of the first listed orbit to its starter (translation conserves the zero-charge condition). For the other four position marks, hash all 31² possibilities on the first two and look for a complementary sum among the 31² possibilities on the last two. Reject repeated actual triangles when an orbit is used more than once. Every valid five-progression placement, even before checking pair disjointness, must appear in this search. **There are no matches.** Hence no Steiner sheet with five progression triangles can exist.

```js
const legal=[[0,1,22],[0,1,24],[0,1,28],[0,2,17],[0,2,20],[0,2,25],[0,3,22],[0,3,24],[0,4,19],[0,4,26],[0,5,19],[0,5,20],[0,6,20],[0,6,24],[0,8,21]];
const ap=[[0,1,2],[0,1,16],[0,2,4],[0,3,6],[0,3,17],[0,4,8],[0,5,10],[0,5,18],[0,6,12],[0,7,14],[0,7,19],[0,8,16],[0,9,18],[0,9,20],[0,10,20]];
const Q=1127075101516813n,g=65239112730078n;
const H=[414775970212193n,395649094316413n,436452692175717n,580149785049811n,1017935205468952n,943813177836343n,386968014818382n,158957889826629n,658576220905832n,807618848810235n,741324661290958n,789340148671048n,616698563389947n,167776242918458n,1n];
const roots=[1n],u=[1,4,14,16,5,25,28,2,10,20,18,7,9,19,8];
for(let s=1;s<31;s++)roots.push(roots[s-1]*g%Q);
if(roots[30]*g%Q!==1n || roots.reduce((a,b)=>a+b,0n)%Q)
  throw Error("bad translation character");
const pairs=t=>[[0,1],[0,2],[1,2]].map(([i,j])=>{
  const a=t[i],b=t[j],d=(b-a+31)%31;
  return d<=15?[d,a]:[31-d,b];
});
const charge=t=>pairs(t).reduce((z,[d,s])=>z+H[d-1]*roots[s],0n)%Q;
if(legal.some(t=>charge(t)!==0n))throw Error("legal orbit not annihilated");
const A=ap.map(t=>roots.map(x=>x*charge(t)%Q));
const M=ap.map(t=>pairs(t).reduce((z,[d])=>z+u[d-1],0)%31);
let multisets=0;
function test(o){
  if(o.reduce((z,j)=>z+M[j],0)%31)return;
  multisets++;
  const [a,b,c,d,e]=o,B=new Map;
  for(let i=0;i<31;i++)for(let j=0;j<31;j++){
    if((b===c&&i===j)||(a===b&&!i)||(a===c&&!j))continue;
    const v=(A[b][i]+A[c][j])%Q;
    if(!B.has(v))B.set(v,[]);
    B.get(v).push([i,j]);
  }
  for(let k=0;k<31;k++)for(let l=0;l<31;l++){
    if((d===e&&k===l)||(a===d&&!k)||(a===e&&!l))continue;
    const v=(3n*Q-A[a][0]-A[d][k]-A[e][l])%Q;
    for(const [i,j] of B.get(v)??[]){
      if(new Set([31*a,31*b+i,31*c+j,31*d+k,31*e+l]).size!==5)continue;
      throw Error("a surviving placement: "+[o,[0,i,j,k,l]]);
    }
  }
}
function visit(o,s){
  if(o.length===5){test(o);return;}
  for(let j=s;j<15;j++)visit([...o,j],j);
}
visit([],0);
if(multisets!==378)throw Error("wrong inventory census");
```

The distinction is physical: five progressions solve the whole distance inventory but cannot solve even one of its nontrivial translation-character components. The obstruction tests actual triangles without assuming the proposed sheet is translation invariant.
