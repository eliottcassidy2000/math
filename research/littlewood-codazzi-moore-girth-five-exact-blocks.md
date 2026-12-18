# No hidden soft Codazzi mode in a diameter-two Moore graph

This is a separate research branch from [Kintali's Hexagon integral-drawing preprint](https://hexagonmath.org/2612.03660v1). It extends the [graph-Codazzi tensor computation](https://github.com/eliottcassidy2000/math/blob/5e6c578a800d0fe89e199156d912be26e52f3a8a/research/riemann-codazzi-full-spectral-gap-kuratowski-petersen.md) prompted by the different [Bourzik–Dani–Nabil arXiv paper](https://arxiv.org/html/2612.03660v1).

**Result.** For every diameter-two Moore graph of degree d≥2, the softest non-scalar mode of the graph-Codazzi operator is attained only in its diagonal character. The whole spectrum, including the off-diagonal multiplicities, depends only on d. In particular this property is not peculiar to Petersen and cannot settle the existence of a degree-57 Moore graph.

## Character blocks

Use the standard graph Lie algebra with orthonormal vertices xᵤ and central zᵤᵥ and brackets [xᵤ,xᵥ]=zᵤᵥ for edges, with one chosen orientation per edge. We use the energy summed over unordered input pairs, and endomorphisms with Frobenius norm. Independent signs on the vertices assign a vertex weight {u} and an edge weight {u,v}. Each symmetric off-diagonal multiplier has character the XOR of its two weights. Distinct characters are orthogonal. Put n=|V| and m=|E|. The table gives integer raw Gram blocks to divide by eight (basis norm squared two, doubled connection):

| character | basis case | raw Gram up to basis signs | number of blocks |
|---|---|---|---:|
| 1 name | xᵤ paired with zᵤᵥ for fixed v | (2d+8) I_d | n |
| 2 names | adjacent vertex pair | 4d−2 | m |
| 2 names | nonadjacent u,v, unique common neighbor w | [[4d,6],[6,12]] | n binom(d,2) |
| 3 names | one edge inside the triple | 2d+6 | m(n−2d) |
| 3 names | two edges inside the triple | [[2d+6,2],[2,2d+6]] | n binom(d,2) |
| 4 names | one disjoint pair of edges | 12 | binom(m,2)−n binom(d,2) |

There are no other nonzero characters. The absence of triangles gives at most two edges on three names. The absence of four-cycles gives at most one common neighbor, and at most one matching on four names. Diameter two gives exactly one common neighbor off every edge. The block counts follow from choosing a center and a pair of branches, or choosing edges then discarding incident pairs.

To check the raw entries, with the connection doubled an oriented edge i→j contributes ∇ᵢxⱼ=z, ∇ⱼxᵢ=−z, ∇ᵢz=∇_z xᵢ=−xⱼ, ∇ⱼz=∇_z xⱼ=xᵢ to the doubled table. If T exchanges two basis vectors, take ∇ᵢTj−∇ⱼTi−2T[i,j] using these doubled connection entries but the original bracket. A vertex–vertex exchange has 4d unit contributions, minus two if adjacent. An edge–edge exchange has four unit contributions and two bracket contributions of magnitude two. For a vertex–edge exchange, the nonincident contributions square to 2d+6; incidence removes two unit terms but creates an aligned cross term of 4. In a mixed two-name block the overlap is supported on the named path of length two and gives ±6; in the wedge three-name block it gives ±2. In a one-name block two incident vertex–edge exchanges overlap only if two of the leaves are adjacent, which is excluded. External incident edges only contribute to the individual norms: a central output names its unique edge, or a mixed input pair would have to exchange both marked central labels, which are not incident to the other branch's outside vertex. The exact replay below directly computes the local overlaps as well as the full orbit-independent census.

Every off-diagonal block has spectrum at least 3/8 after division. The only check besides the scalar bounds and the two equal diagonals is the block [[4d,6],[6,12]]−3I, whose determinant is 9(4d−3)−36>0 for d≥2.

## Compare with the diagonal

For each Laplacian eigenvalue ℓ the diagonal block from the unsigned incidence map has trace (3d−ℓ+6)/4 and determinant 3ℓ/16. The connected scalar mode at ℓ=0 is removed. For d≥2 in this family the smallest nonzero Laplacian eigenvalue is ℓ=d−(−1+√(4d−3))/2≤d; the other vertex eigenvalue is strictly larger. The smaller root grows strictly with ℓ because the trace falls and the positive determinant rises. The characteristic polynomial at 3/8 is (18(ℓ−d)−27)/64<0. So the lowest diagonal root is strictly below the off-diagonal floor. Extra edge-diagonal modes have eigenvalue 3/2 and cannot win. In particular:

- Petersen (d=3) gives (13−√145)/8, multiplicity 5.
- Hoffman–Singleton (d=7) gives (11−√106)/4, multiplicity 28.
- A hypothetical degree-57 Moore graph would give (127−√15529)/8, multiplicity 1729. The two nonconstant adjacency eigenvalues would be 7 and −8; trace zero and dimension 3250 give 1729 copies of 7.

The degree-57 statement is conditional and uses no existence assumption beyond the displayed implication.

## Replay

The integer Gram census checks the 5-cycle, Petersen and the 50-vertex Hoffman–Singleton construction. It also verifies directly that all three input graphs have the Moore common-neighbor rule and that every block matches the degree table.

```js

function spectra(n,E){
 const N=n+E.length,C=Array.from({length:N},()=>[]),B=new Map(),A=[];
 function set(i,j,k,w){C[j].push([i,k,w])}
 E.forEach(([i,j],r)=>{const z=n+r;A[z]=[i,j];
 set(i,j,z,1);set(j,i,z,-1);set(i,z,j,-1);set(z,i,j,-1);set(j,z,i,1);set(z,j,i,1);});
 const masks=Array.from({length:n},(_,i)=>1n<<BigInt(i)).concat(E.map(([i,j])=>(1n<<BigInt(i))|(1n<<BigInt(j))));
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){
  const h=masks[a]^masks[b],v=new Map();
  function add(i,j,k,w){if(i===j)return;if(i>j)[i,j,w]=[j,i,-w];let p=(i*N+j)*N+k;v.set(p,(v.get(p)??0)+w);}
  for(const [i,k,w] of C[b])add(i,a,k,w);
  for(const [i,k,w] of C[a])add(i,b,k,w);
  if(A[a])add(...A[a],b,-2);
  if(A[b])add(...A[b],a,-2);
  if(!B.has(h))B.set(h,[]);B.get(h).push([a,b,v]);
 }
 const out={};
 for(const [h,V] of B){
  const G=V.map(([, ,v])=>V.map(([, ,w])=>{let t=0;for(const [k,x] of v)t+=x*(w.get(k)??0);return t}));
  const size=h.toString(2).replace(/0/g,"").length;
  const typ=JSON.stringify([size,G.length,G.map((r,i)=>r[i]).sort((a,b)=>a-b),G.flatMap((r,i)=>r.slice(i+1).map(Math.abs)).sort((a,b)=>a-b)]);
  out[typ]=(out[typ]??0)+1;
 }
 return out;
}
const E5=Array.from({length:5},(_,i)=>[[i,(i+1)%5]]).flat();
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i+5,(i+2)%5+5],[i,i+5]]).flat();
const H=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 const u=5*a+b,v=25+u;
 H.push([u,5*a+(b+1)%5],[v,25+5*a+(b+2)%5]);
 for(let c=0;c<5;c++)H.push([u,25+5*c+(b+a*c)%5]);
}
for(const [d,G] of [[2,E5],[3,P],[7,H]]){
 const n=d*d+1,m=G.length,T={};const put=(s,k,a,b,c)=>T[JSON.stringify([s,k,a,b])]=c;
 const A=Array.from({length:n},()=>new Set());for(const [u,v] of G){A[u].add(v);A[v].add(u);}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i].size!==d||[...A[i]].filter(v=>A[j].has(v)).length!==(A[i].has(j)?0:1))throw Error("Moore criterion");
 const c=n*d*(d-1)/2, v=Array(d).fill(2*d+8);
 put(1,d,v,Array(d*(d-1)/2).fill(0),n);
 put(2,1,[4*d-2],[],m);
 put(2,2,[4*d,12].sort((a,b)=>a-b),[6],c);
 put(3,1,[2*d+6],[],m*(n-2*d));
 put(3,2,[2*d+6,2*d+6],[2],c);
 put(4,1,[12],[],m*(m-1)/2-c);
 const R=spectra(n,G);if(Object.keys(R).length!==6||Object.keys(T).some(k=>T[k]!==R[k]))throw Error("Gram census");
 console.log(d,Object.values(R).reduce((a,b)=>a+b,0));
}
```
