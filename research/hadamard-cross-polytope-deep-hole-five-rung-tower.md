# The 84-contact deep-hole lattice has a five-rung ordinary Aut tower

Start with [the 6D checkerboard extension](https://github.com/eliottcassidy2000/math/blob/c019b16ab79fa3a95f5c2604bdc35104e24fede1/research/hadamard-cross-polytope-parity-cover-next-dimension.md). Let L=D₆ ∪ (q+D₆), q=(1/2)^6, let x=e₁+(1/4)^6, and let M=L ∪ (x+L). Its shortest ℓ₁ shell has 84 vectors. Keep the ℓ₁ metric and the lattice center marked. We compute the **ordinary automorphism tower of the resulting metric stabilizer**, not the abstract additive lattice automorphism group.

## Geometric origin of the first group

Linear ℓ₁ isometries are signed permutations. The half-integral sublattice L=M∩(1/2 Z)^6 is intrinsic to this coordinate action. Preserving L requires an even number of negative signs, since q changes by an integer vector of precisely that parity. The chosen deepest hole has all plus signs in the folded even-parity sign cube. So its class is fixed exactly when no signs or all six signs change. Every coordinate permutation preserves it: the permutation of e₁ is still the same odd integer coset. Thus the stabilizer is S₆×C₂, with the extra involution acting by global reflection.

## The ordinary tower

Let K=Aut(A₆), let W=F₂²⊗F₂², and let G₀=GL₂(2) act on its first tensor factor. Write G₁=GL₂(2)×GL₂(2) on the two factors; G₂=G₁⋊C₂ includes the tensor-factor exchange. Rung 0 is the geometric stabilizer. The rungs are:
`
  0: S₆ × C₂
  1: K × C₂
  2: K × C₂²
  3: K × (W ⋊ G₀)
  4: K × (W ⋊ G₁)
  5: K × (W ⋊ G₂), complete.
`

The standard exceptional-group fact is [Out(A₆)=C₂²](https://research-repository.st-andrews.ac.uk/bitstream/handle/10023/23416/MunSeeChangPhDThesis.pdf?isAllowed=y&sequence=3#page=123). Also K is complete: A₆ is its unique minimal nontrivial normal subgroup, since any normal subgroup disjoint from A₆ would centralize it; restriction embeds Aut(K) into Aut(A₆)=K, and the inner group already has size |K|. The copy of S₆ inside K is normal since it contains A₆ with index two in K; restriction and conjugation therefore also give Aut(S₆)=K. The abelianization of S₆ is C₂, whereas that of K is C₂² (perfect A₆ and abelian outer quotient). This is why the old central marker stays one-dimensional at the first step and becomes two-dimensional at the second. More explicitly for any such centerless complete factor B, Aut(B×C₂ʳ) is B times Hom(B_ab,C₂ʳ)⋊GLᵣ(2); the analogous formula also applies with Aut(B) in place of B if its action on B_ab is trivial, as for B=S₆ by the unique sign character.

For the last three rungs all G_i have trivial 2-core. Their normal 3-subgroups are C₃, C₃² and C₃², respectively, and are self-centralizing in G_i. They have no fixed vectors on W. Thus W is the characteristic 2-core of each affine group W⋊G_i. Coprime averaging kills any cocycle on the normal odd subgroup, after which every remaining cocycle value is fixed by it and hence zero. So the ordinary Aut step is precisely enlarging the linear complement to its normalizer in GL(W).

The normalizers have order 36,72,72, thus are respectively G₁,G₂,G₂ (the inclusions are immediate). Here is an independent exhaustive verification on the 20,160 invertible matrices, using columns as bit vectors:
```js
const id=[1,2,4,8],act=(a,x)=>a.reduce((u,c,i)=>u^((x>>i&1)?c:0),0);
const mul=(a,b)=>b.map(x=>act(a,x)),key=a=>a.join(",");
function gl(n){const l=[];function f(a,span){if(a.length===n){l.push(a);return;}for(let x=1;x<1<<n;x++)if(!span.has(x))f([...a,x],new Set([...span,...[...span].map(y=>x^y)]));}f([],new Set([0]));return l;}
const GL2=gl(2), GL4=gl(4);
const ten=(a,b)=>[0,1,2,3].map(k=>{const i=k>>1,j=k&1;let x=0;for(let u=0;u<2;u++)for(let v=0;v<2;v++)if((a[i]>>u&1)&&(b[j]>>v&1))x|=1<<(2*u+v);return x;});
const G0=GL2.map(a=>ten(a,[1,2])),G1=GL2.flatMap(a=>GL2.map(b=>ten(a,b))),G2=[...G1,...G1.map(a=>mul(a,[1,4,2,8]))];
const L=new Map(GL4.map(a=>[key(a),a]));let count=[];
for(const G of [G0,G1,G2]){
  const H=new Set(G.map(key));let n=0;
  for(const A of L.values()){
    // A G = G A as sets, so no inversion is needed.
    const right=new Set(G.map(g=>key(mul(g,A))));
    if(G.every(g=>right.has(key(mul(A,g)))))n++;
  }
  count.push(n);
}
if(count.join()!=="36,72,72")throw Error(count.join());
```
The affine factors are centerless and directly indecomposable. For G₀, any putative direct factors project to commuting normal factors of the indecomposable S₃; the factor projecting trivially would lie in W^G₀=0. For G₁ and G₂ the translation module W is irreducible (the two GL₂(2) actions generate the full tensor matrix algebra), and the action is faithful. Therefore every nontrivial normal factor contains W, so no direct decomposition exists. Their orders 96,576,1152 are all different from |K|=1440, so ordinary Aut acts separately on the two centerless factors. The first three rungs have center; the next two have strict outer enlargements; rung five really is first complete.

This gives a concrete geometric instance of the exceptional six-label tower, in contrast to [the four-label single-center loop](undefined). It does not presume a solution of the unrestricted cross-polytope kissing problem.