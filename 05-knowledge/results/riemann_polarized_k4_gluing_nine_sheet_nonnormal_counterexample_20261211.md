# Nine sheets for a polarized K4, although the determinant voltage vanishes

This extends the [split trace-dual cover result](littlewood_determinant_voltage_trace_dual_minimal_graph_cover_20261211.md). We work with actual symplectic lattice transport, not just orders or projective similitudes. In a rational rank-four K4, a trace-self-dual overorder already glues downstairs, and compatible local polarized lattices exist separately at every vertex. But a cover carrying polarized lattices needs nine sheets. A variant still needs nine sheets if arbitrary connected covers are permitted and eighteen if the cover must be regular. The distinction is a stabilizer, not a determinant.

## 1. An adjoint-stable order whose polarized choices form a projective line

Let J=[[0,1],[-1,0]], and use the form diag(J,10J) in the rational frame where the displayed reference lattice Λ is Z^4. Let O be the following full unital order in 2-by-2 blocks:
```
[ M_2(Z)       10 M_2(Z)          ]
[ M_2(Z)       Z I + 10 M_2(Z)    ]
```
Closure under multiplication follows from the factor 10 on the upper-right block. Symplectic adjoint interchanges the off-diagonal blocks with precisely that factor and preserves each diagonal condition, so O is adjoint-stable. It sits inside End(Λ), which is matrix-trace self-dual.

At p=2 or 5, set R=Z_p. The two block idempotents belong to O, so an O-stable lattice splits as L1⊕L2. Full M_2(R) action on L1 gives L1=p^a R², and the two off-diagonal blocks force p^a R² ⊂ L2 ⊂ p^(a−1) R². Conversely those bounds imply O-stability: the second diagonal block acts scalarly mod p. If the lattice is symplectically self-dual then a=0, by the unimodular first J block. In the second block the discriminant module p^(−1)R²/R² has dimension two over F_p, with a nondegenerate alternating pairing into p^(−1)R/R. The self-dual intermediate lattices are exactly the inverse images of lines, so the polarized choices are P¹(F_p). At all other primes O is a full matrix order and its unique polarized lattice is Λ_p.

For a graph with transports diag(I,g), g in SL_2(Z), both O and Λ are preserved, and the action on polarized choices is reduction on
`S = P¹(F_2) × P¹(F_5)`.
A tuple in S gives an actual rational lattice by intersecting its local prescriptions; CRT separates them, and self-duality and O-stability are checked at every localization. This gives a bijection, not just a necessary local screen.

## 2. Cover degree is smallest orbit size

After trivializing a spanning tree, let G be the joint permutation image of the based loop group F on S. A connected based cover given by H ≤ F supports a compatible polarized lattice exactly when H fixes a tuple s. Necessity comes from transport around loops; sufficiency transports s along paths on the cover. Therefore H lies in the inverse image of a point stabilizer G_s, and the least possible number of sheets is min |G·s|. A regular cover with a compatible tuple instead requires H to lie in the inverse image of the kernel of the action on that tuple's full orbit: normality fixes every translate of s. Thus the least regular degree is the minimum size of the permutation image on an orbit. Neither number is in general the size of the full image, and this obstruction is independent of the (here identically zero) determinant voltage.

## 3. Explicit K4 examples

Let E(t)=[[1,t],[0,1]] and F(t)=[[1,0],[t,1]], and put U(k)=E(−k) F(k) E(−2k). Put identity on the star at 0. On the chords 1→2 and 1→3 put respectively diag(I,U(5)) and diag(I,U(6)). Both have determinant 1, so all trace-dual loop voltages vanish. U(5) is identity mod 5 and U(6) identity mod 2; at their active primes both reduce to C=[[0,−1],[1,−1]]. Its polynomial x²+x+1 is irreducible over F_2 and F_5, so it has no fixed lines, and since C³=I its line orbits have size three. The independent actions give G=C3×C3, with two orbits of size nine. Thus locally there are three choices at 2 and six at 5, but every polarized gluing cover uses at least nine sheets. Every individual loop has a return period dividing three.

For the variant put diag(I,E(5)) on 2→3. Mod 2 this transposes two lines and fixes one; mod 5 it is the identity. So G=S3×C3. Every orbit again has size nine, with point stabilizer of size two, but its core (the intersection of its conjugates) is trivial. A minimal repair has nine sheets and is not regular; the smallest regular repair has eighteen sheets. The repair graphs with nine sheets both have 36 vertices and differ already in their triangle counts: the regular first example has nine triangles, the nonregular variant three. The third chord destroys six lifts of base triangles without changing the minimum number of sheets.

Dictionary: a surviving set of marks can carry a genuine permutation action, rather than a single abelian voltage. Contrast the Rule 30 two-sheet return, where every nontrivial transitive orbit action is regular. In this example the first determinant certificate is blind at both primes; the second read is the action on actual polarized choices. This is a finite graph model and is not a global shtuka.

## Exact finite replay

Enumerate the two line permutations, the joint group, and the first nine adjacency traces of a smallest repair in each case. Lines are slopes 0,…,p−1 and infinity p.

```js
console.log((function(){
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const E=t=>[1,t,0,1], F=t=>[1,0,t,1];
const U=k=>mul(mul(E(-k),F(k)),E(-2*k));
const gs=[U(5),U(6),E(5)];
const line=(g,i,p)=>{
 const [a,b,c,d]=g,x=i===p?1:i,y=i===p?0:1;
 const X=mod(a*x+b*y,p),Y=mod(c*x+d*y,p);
 if(Y===0)return p;
 for(let j=0;j<p;j++)if(mod(j*Y-X,p)===0)return j;
};
const perm=(g,p)=>Array.from({length:p+1},(_,i)=>line(g,i,p));
const pm=gs.map(g=>[perm(g,2),perm(g,5)]);
const join=(a,b)=>a.map(i=>b[i]);
const closure=(generators,n)=>{
 let id=Array.from({length:n},(_,i)=>i), out=[id], seen=new Set([id.join()]);
 for(const s of out)for(const g of generators){const t=join(s,g),k=t.join();if(!seen.has(k)){seen.add(k);out.push(t);}}
 return out;
};
const both=pm.map(([a,b])=>Array.from({length:18},(_,i)=>6*a[Math.floor(i/6)]+b[i%6]));
const results=[];
for(let m of [2,3]){
 const G=closure(both.slice(0,m),18);
 const orb=[...new Set(G.map(g=>g[0]))].sort((a,b)=>a-b); const s=orb.length;
 const E0=[[0,1,-1],[0,2,-1],[0,3,-1],[1,2,0],[1,3,1],[2,3,m===3?2:-1]];
 const A=Array.from({length:4*s},()=>[]);
 for(const [u,v,k] of E0)for(let j=0;j<s;j++){
   const i=k<0?j:orb.indexOf(both[k][orb[j]]);
   A[s*u+j].push(s*v+i); A[s*v+i].push(s*u+j);
 }
 let traces=Array(9).fill(0);
 for(let i=0;i<A.length;i++){
   let v=A.map((_,j)=>+(i===j));
   for(let t=0;t<traces.length;t++){traces[t]+=v[i];v=A.map(ns=>ns.reduce((a,j)=>a+v[j],0));}
 }
 results.push({groupSize:G.length,orbitSize:s,vertices:A.length,traces});
}
if(JSON.stringify(results.map(r=>[r.groupSize,r.orbitSize]))!=="[[9,9],[18,9]]")throw Error("wrong group");
return {gs,pm,results};
})());
```
