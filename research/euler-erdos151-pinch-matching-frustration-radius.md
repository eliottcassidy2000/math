# Exact matching-preserving seam frustration on K₃,₃, cube, Petersen

This extends [the cubic pinch Gram calculation](https://github.com/eliottcassidy2000/math/commit/5887c526c08053d67ea3e4106e0250067a8da9db), not the full edge-coloring conjecture. Preserve a perfect matching M of the equal-hearing corners, but allow a physical pinch seam to fail its demand that both cross-comparisons have opposite high colors. Count failed seams, not distinct physical lower-page labels. This constraint is complementary to [the partial-correspondence solution](https://github.com/eliottcassidy2000/math/commit/e62fe3d031e08cb1d9a05a8712ad9b7156bc4f97), which does not preserve M.

Each matching and actual twist word t produces an affine defect vector b. The target module phase difference is 1 on M. Off M it is 1 xor t_e xor the two local indices (the index of the chosen matched edge among the two remaining incident edges, in fixed local order). A phase assignment contributes a cut vector δs. Thus the cost is
```
min over perfect matchings M of d_Hamming(b_M(t), Cut(H)).
```
Equivalently, the optimum for M is the least number of edge indicators whose syndrome equals b_M(t) paired with a cycle basis. All cycles must have zero pairing after repair; this is both necessary and sufficient by tree propagation. No assumption about evenness of ribbon boundary circuits enters this formula. Failing a seam with this matching convention activates both comparisons; the two demands can still conflict with other seams after identifying physical low labels. That further constraint is not included.

Exact results in increasing cost order:
- K₃,₃: 152, 354, 6; radius 2.
- Cube: 896, 3042, 158; radius 2.
- Petersen: 2852, 23390, 6524, 2; radius 3.

The zero layer independently reproduces the Gram census. Even on bipartite systems with every ribbon boundary even, one matching-preserving seam relaxation need not suffice.

Archive transfers: [Petersen cut-code oriented triple checks](https://github.com/eliottcassidy2000/math/commit/db23b5a4b783073ff5a85863a3a7bb05a31d55b8), [common-origin probe cut-code thresholds](https://github.com/eliottcassidy2000/math/commit/dce50af5db92df70a95a20fefb9f88e33489329e), [twisted physical cut code](https://github.com/eliottcassidy2000/math/commit/a6444c0b45ef869f0ba82690ba98653be986e2d0).

```js
function run(name,n,E){
const A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i);});
const M=[];function match(s,P){if(s===(1<<n)-1){M.push(P);return;}let v=A.findIndex((_,i)=>!(s>>i&1));for(let i of A[v]){let [a,b]=E[i],w=a^b^v;if(!(s>>w&1))match(s|(1<<v)|(1<<w),P.concat(i));}}match(0,[]);
const hist={};for(let t=0;t<1<<E.length;t++){
 let best=E.length;
 for(const P of M){let Pm=P.reduce((s,i)=>s|1<<i,0),at=A.map(r=>r.find(i=>Pm>>i&1));let b=E.reduce((s,[u,v],i)=>{
  if(Pm>>i&1)return s|1<<i;
  const h=A[u].filter(j=>j!==i).indexOf(at[u])^A[v].filter(j=>j!==i).indexOf(at[v]);
  return s|((1^h^(t>>i&1))<<i);
 },0);
 for(let x=0;x<1<<(n-1);x++){let d=0;for(let i=0;i<E.length&&d<best;i++){let [u,v]=E[i];d+=((b>>i)^(x>>u)^(x>>v))&1;}if(d<best)best=d;if(!best)break;}
 if(!best)break;
 }hist[best]=(hist[best]??0)+1;
}
console.log({name,perfectMatchings:M.length,hist});
}
run("K3,3",6,Array.from({length:9},(_,i)=>[Math.floor(i/3),3+i%3]));
run("cube",8,Array.from({length:8},(_,i)=>[1,2,4].filter(k=>!(i&k)).map(k=>[i,i|k])).flat());
run("Petersen",10,Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]]).flat());

```
