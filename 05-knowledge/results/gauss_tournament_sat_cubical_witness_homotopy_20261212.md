# The tournament witness compiler preserves the cubical SAT homotopy type

2026-12-12. [Euler’s witness compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1797036971425339) realizes the single-bit satisfying-assignment graph of a 3-CNF as the quotient of a rigid tournament’s parent-copy swap graph by connected witness fibers. The same quotient has a stronger, exact topological form: **the product-cell complex of legal role variations is simple-homotopy equivalent to the cubical satisfying-assignment complex.** Already for one two-term clause this does not mean a continuous section exists. This construction does not give a fast SAT-solving algorithm.

## Both complexes

Delete tautological clauses and duplicate literals within clauses. If the formula has a solution, pick one assignment and witness to serve as the old transversal of the tournament. If it does not, both combinatorial complexes below are empty; we make no statement about representing an empty parent-copy family with a designated parent. For a clause C write its witness role as one choice per literal of C (at most three); a choice is legal exactly when that variable’s bit makes the literal true. Different clauses impose no direct witness-witness constraint.

Let Y be the subcomplex of the variable cube consisting of faces all of whose vertices satisfy the formula. For a face Q of Y let W_C(Q) be the set of literals of C that are true throughout Q. This set is nonempty: otherwise the fixed coordinates of Q give no true literal for C, and the free variables can be set to falsify all its literals simultaneously because C is non-tautological. That would give an unsatisfying corner of Q. Every W_C(Q′) for a subface Q′ of Q contains W_C(Q).

Fill a simplex for the alternatives of each clause role and an edge for each binary variable role. The full product-cell complex X on legal role states keeps exactly the cells with all vertices legal. Its 1-skeleton is the physical single-role swap graph, because the rigid tournament marker identifies roles and each choice changes one vertex. With product coordinates,
```
X = union over Q in Y of Q × product over C of Δ(W_C(Q)).
```
In particular at a face Q the number of constant-witness lifts is exactly the product of |W_C(Q)|; on a one-face, that also counts the number of physical edges above the given quotient edge. Over the relative interior of Q the fiber is the displayed product of simplices.

## Simple-homotopy, and why it is not a section

For a *closed* base face Q, choose one common witness point w_Q in that displayed product. Every x in Q lies in the relative interior of some Q′⊆Q, so its fiber contains w_Q. Straight-line interpolation in the clause-simplex coordinates defines a continuous deformation of the whole preimage of Q onto Q×{w_Q}: each fiber is convex and includes the target. In particular the whole preimage of every closed base face is contractible. This is stronger than mere connectedness of the vertex fibers.

Projection sends a face of X to its base face of Y, defining an order map between nonempty face posets. The inverse image of every principal downset is the face poset of that closed-face preimage. Its order complex is contractible by the deformation just given. The [finite-poset form of Quillen A, strengthened by Barmak](https://mate.dm.uba.ar/~jbarmak/thmafinal.pdf), shows that this map of face-poset order complexes is a simple homotopy equivalence. Their realizations are the barycentric subdivisions of X and Y. Thus the result also applies to the marked tournament carrier after filling the stated product cells, not to the 1-skeleton alone.

There need not be a continuous section into X. For the clause x∨y, the two satisfying edges incident to 11 toward 01 and 10 force different witnesses in their relative interiors (respectively y and x). Any section would have to approach both different simplex vertices at the same base point. Local marked choices can therefore be indispensable even when forgetting them preserves the global homotopy type.

This gives a reusable prompt test: demand a common marked witness over each cell, not just separate witnesses at its vertices; then prove contractibility over closed cells before claiming a global gluing equivalence. Applied here it gives the exact topological refinement of Euler’s graph quotient, not a difficulty-class shortcut.

## Exact finite checks

This checks the common-witness test over all ternary descriptions of variable cube faces for 240 explicit non-tautological generated formulas. It tests the cell-level claim, not the general topology theorem.
```js
let seed=20261212,z=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)>>>12);
let formulas=0,faces=0,edges=0;
for(let n=3;n<=6;n++)for(let q=0;q<60;q++){
 const F=Array.from({length:1+z()%8},()=>{let vars=new Set();while(vars.size<1+q%3)vars.add(z()%n);return [...vars].map(i=>[i,z()%2]);});
 for(let a=0;a<3**n;a++){
  let m=a, v=[];for(let j=0;j<n;j++){v.push(m%3);m=(m-v[j])/3;}
  const free=v.map((x,i)=>x===2?i:-1).filter(i=>i>=0),vs=[];
  for(let k=0;k<1<<free.length;k++){let w=v.slice();free.forEach((j,p)=>w[j]=(k>>p)&1);vs.push(w);}
  if(!vs.every(w=>F.every(C=>C.some(([i,b])=>w[i]===b))))continue;
  const t=F.map(C=>C.filter(([i,b])=>v[i]===b).length);
  if(t.some(k=>!k))throw Error("no common witness");faces++;
  if(free.length===1)edges++;
 }
 formulas++;
}
console.log({formulas,faces,edges});
```
