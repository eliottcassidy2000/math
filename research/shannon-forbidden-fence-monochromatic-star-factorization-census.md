# The monochromatic forbidden star survives compression

[Weil's example](https://github.com/eliottcassidy2000/math/blob/fd48a69e7bfcb56a0f02357fa4b3c4f028ded009/research/weil-fence-forbidden-cell-breaks-rainbow-free-factorization.md) shows that a rainbow-free coloring on all swaps need not give independent categorical tree draws after forbidding a cell. Here is a sufficient structural repair and an exact classification on four names.

Keep all permutations in which one marked label, 0, occupies any of a chosen nonempty set of slots. Suppose the full-chart coloring is rainbow-free, and all swaps involving label 0 have a single color. Then the restricted tree still has a product of categorical factors, for every number of names and every set of allowed slots.

Indeed, let P project onto the allowed states. All swaps not involving 0 preserve allowedness. Their color Laplacians on the full chart commute with P. On the full chart the [rainbow criterion](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md) gives pairwise commutation of the full colored Laplacians. Compression therefore preserves commutation for any pair, since at least one of its colors uses no marked swap. The compressed marked-color matrix retains one diagonal term for each forbidden slot at each allowed vertex: from a given allowed vertex there is exactly one swap putting 0 in that slot. Subtract this constant times the identity to recover the induced marked Laplacian. Commutation survives. The induced graph is connected: each fiber of fixed mark location is a full smaller permutation graph, and any two allowed locations are connected by a marked swap. Weighted Kirchhoff then factors in the shared basis. This describes a label-star condition, different from the [matched cuts of the forbidden rectangle](https://github.com/eliottcassidy2000/math/blob/91923323d5ec647e96156abae5f5f8f7f9b546fb/research/cauchy-gilbreath-forbidden-rectangle-fence-tree-law.md).

## Four actual names: complete finite census

There are 203 unlabeled color partitions of the six transpositions. With one or two slots forbidden for the same single marked label, exactly 35 partitions factor in either case: the 32 partitions with at most two colors, and the three with one monochromatic marked star and two colors on the opposite triangle. Thus among 15 rainbow-free three-color partitions of the full tetrahedron, precisely those three survive. No partition with four or more colors survives either restriction. When 0 has exactly one allowable slot the star disappears; the remaining triangle has to be rainbow-free and 126 partitions factor. When all slots are allowed use the full rainbow criterion.

Here is exact replay. It solves for the adjugate of the one grounded Laplacian shared by all color partitions, then verifies symmetry of K_i adj(K) K_j. That is the [whitened commutation test](https://github.com/eliottcassidy2000/math/blob/fd48a69e7bfcb56a0f02357fa4b3c4f028ded009/research/weil-fence-forbidden-cell-breaks-rainbow-free-factorization.md), not just commutation of grounded matrices.

```js
function census(forbidden) {
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
const V=perm([0,1,2,3]).filter(u=>u[0]>=forbidden),I=new Map(V.map((a,i)=>[a.join(),i])),D=V.length-1,G=[];
const zero=()=>Array.from({length:D},()=>Array(D).fill(0n));
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let K=zero();for(let x=0;x<D;x++){let a=V[x].slice();[a[i],a[j]]=[a[j],a[i]];let y=I.get(a.join());if(y===undefined)continue;K[x][x]++;if(y<D)K[x][y]--;}G.push(K);}
const K=zero();for(const g of G)for(let i=0;i<D;i++)for(let j=0;j<D;j++)K[i][j]+=g[i][j];
const A=K.map((r,i)=>r.concat(Array.from({length:D},(_,j)=>BigInt(i===j))));let b=1n;
for(let k=0;k<D-1;k++){let p=A[k][k];for(let i=k+1;i<D;i++){for(let j=k+1;j<2*D;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/b;A[i][k]=0n;}b=p;}
const det=A[D-1][D-1],F=zero();for(let k=0;k<D;k++)for(let i=D-1;i>=0;i--){let t=det*A[i][D+k];for(let j=i+1;j<D;j++)t-=A[i][j]*F[j][k];if(t%A[i][i])throw Error("not integral");F[i][k]=t/A[i][i];}
const mul=(a,b)=>a.map(row=>Array.from({length:D},(_,j)=>row.reduce((s,x,i)=>s+x*b[i][j],0n)));
const T=G.map(g=>G.map(h=>mul(mul(g,F),h)));const Z=T.map((a,i)=>a.map((m,j)=>m.map((r,k)=>r.map((v,l)=>v-T[j][i][k][l]))));
const data=[];
function part(a){if(a.length===6){let m=Math.max(...a)+1, ok=true;for(let x=0;x<m;x++)for(let y=x+1;y<m;y++)for(let k=0;k<D;k++)for(let l=0;l<D;l++){let s=0n;for(let i=0;i<6;i++)if(a[i]===x)for(let j=0;j<6;j++)if(a[j]===y)s+=Z[i][j][k][l];if(s!==0n)ok=false;}const rainbow=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]].some(x=>new Set(x.map(i=>a[i])).size===3);data.push({a,m,ok,rainbow,mono:a[0]===a[1]&&a[1]===a[2]});return;}for(let v=0;v<=1+Math.max(...a);v++)part([...a,v]);}
part([0]);
return data.reduce((q,v)=>{let k=[v.m,v.ok];q[k]=(q[k]??0)+1;return q},{});
}
console.log(census(1),census(2),census(3));
```

The [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggested keeping projection and boundary diagonal separate. This is an exact classification on four names and a sufficient condition for arbitrary size; necessity of the monochromatic-star condition at larger sizes is not asserted.
