# Seven directions are necessary for the F₅³ matroid–gluing failure

[Hadamard's seven-direction example](./hadamard_direction_gluing_distinguishes_equal_matroids_20261212.md) shows that identical matroid, rational rank and index can still give different Smith factors. Two sharp boundaries hold:

* Over F₂ or F₃ the labelled direction matroid **does** determine the integral gluing, in every ambient dimension.
* Over F₅³, for at most six directions, the matroid still determines **every** Smith factor. Seven is the first size where it fails. Below is the finite enumeration with a normalized seven-direction witness.

## Why two and three are genuinely different from five

A linear change of the ambient coordinates permutes the actual point lattice and its zero-sum layer. Rescaling a direction does not change its level-set operator. Thus projectively equivalent direction matrices have isomorphic integral gluing. The [Brylawski–Lucas uniqueness theorem](https://www.math.canterbury.ac.nz/~c.semple/papers/SW96a.pdf) gives projective uniqueness over the binary and ternary fields. A direct form explains why this is a **gluing** assertion, not just a rank coincidence.

Choose the same matroid basis in both representations and put their matrices in the form [I|A] and [I|B]. The fundamental circuits determine exactly the nonzero support of A and B. The support is a bipartite graph between basis rows and other columns. The ratios B_ij/A_ij are edge labels; ratios arising from row and column scalings are exactly those whose alternating product around each support cycle is one. It is enough to check chordless cycles, since chords split cycles.

A chordless support cycle supplies a square minor with just two nonzero determinant terms. Its singularity is recorded by the matroid, by filling the unused rows with their identity columns. Over F₃ the two terms are ±1, so the zero/nonzero bit determines their ratio; over F₂ there is not even a nontrivial ratio choice. Thus the alternating product of the A/B ratios is one on every such cycle. A spanning forest now specifies row/column factors globally. In contrast, over F₅, nonzero minor status no longer identifies the ratio of its two terms. Keeping the actual alternating product on the chordless cycles is sufficient over any field, but the mere rank data may forget it. This is the finite “same graph, different gluing” seam.

## Exact F₅³ threshold

Rank at most two is covered by the [planar direction theorem](https://github.com/eliottcassidy2000/math/commit/d5f2826c4029851957769953e4d059ebd3f2f251) and the [ambient inflation law](./hadamard_integral_direction_gluing_detects_dimension_20261212.md): on a plane the result depends only on the number of distinct directions, so the matroid knows it. For rank three map a chosen basis to 100,010,001. The remaining directions are chosen from 28 projective points. Quotient this list by diagonal rescalings and permutations of the three named basis axes, keeping the chosen basis distinguished. The numbers of representative subsets at sizes 3 through 7 are 1,2,9,50,252. In parallel take the lexicographically minimal dependent-triple bitmask under permutations of the three basis labels and of the other labels. Two configurations with the same matroid can always choose corresponding bases, so checking equality at this finer basis-marked level suffices. For every matching key through size six the complete Smith pair agrees.

Here is a small normalized witness beyond that threshold:

    A: 100,010,001,101,110,112,143
    B: 100,010,001,101,110,114,132.

The dependent triples are 125,134,167,356 in both. The Smith pairs (#25,#5) are (13,14) and (12,16), respectively, so both orders are 5^40. The quadratic relation lines have respective generators (4,3,1,4,2,4,1) and (3,4,1,4,1,1,1), with squared norms 3 and 0 mod 5. The mod-5 degree blocks are (3,6,3,1) and (3,5,3,1). This also supplies a second clean chart for the original isotope: its entire linear support geometry is unchanged, while one paired quadratic direction becomes isotropic.

## Runnable exhaustive check through size six and the explicit failure

For an input basis e_y−e_0 of the zero-sum lattice, the projection numerator modulo 25 has entry Σ_l(1_[l(x)=l(y)]−1_[l(x)=0]). Drop one output coordinate, since the output sum is zero. The image of that matrix modulo 25 is exactly the image of the rational projection modulo the integral point lattice, hence the gluing quotient. Unit and valuation-one Smith pivots give the factors of orders 25 and 5.

```js
const mod=(a,p=5)=>(a%p+p)%p, inv=[0,1,3,2,4];
const V=[[1,0,0],[0,1,0],[0,0,1]];
for(let y=0;y<5;y++)for(let z=0;z<5;z++)if(y||z)V.push([1,y,z]);
for(let z=1;z<5;z++)V.push([0,1,z]);
function* per(a){
  if(!a.length){yield [];return;}
  for(let i=0;i<a.length;i++)for(const b of per(a.filter((_,j)=>i!==j)))
    yield [a[i],...b];
}
function* choose(s,k){
  if(!k){yield [];return;}
  for(let i=s;i<=31-k;i++)for(const b of choose(i+1,k-1))yield[i,...b];
}
const P=[...per([0,1,2])],lookup=new Map(V.map((r,i)=>[r.join(),i])),acts=[];
for(const f of P)for(let a=1;a<5;a++)for(let b=1;b<5;b++){
  acts.push(V.map(v=>{
    const r=f.map((i,j)=>mod(v[i]*[1,a,b][j])),z=inv[r.find(x=>x)];
    return lookup.get(r.map(x=>mod(x*z)).join());
  }));
}
const sym=q=>Math.min(...acts.map(g=>q.reduce((s,x)=>s+2**g[x],0)));
const det=(a,b,c)=>mod(a[0]*(b[1]*c[2]-b[2]*c[1])-
   a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]));
function mask(S){
  let m=0,r=0;
  for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)
    for(let k=j+1;k<S.length;k++,r++)if(!det(V[S[i]],V[S[j]],V[S[k]]))m+=2**r;
  return m;
}
function key(q){
  let d=Infinity;for(const a of P)for(const b of per(q))d=Math.min(d,mask([...a,...b]));
  return d;
}
const pts=Array.from({length:125},(_,i)=>[i%5,Math.floor(i/5)%5,Math.floor(i/25)]);
const val=V.map(v=>pts.map(x=>mod(x.reduce((s,y,i)=>s+y*v[i],0))));
const uinv=Array.from({length:25},(_,i)=>Array.from({length:25},(_,j)=>j)
               .find(j=>mod(i*j,25)===1)??0);
function smith(S){
  const T=Array.from({length:124},(_,i)=>Array.from({length:124},(_,j)=>
    mod(S.reduce((s,l)=>s+ +(val[l][i]===val[l][j+1])- +(val[l][i]===0),0),25)));
  const ans=[0,0];
  for(let k=0;k<124;k++){
    let x=-1,y=-1,r=2;
    outer:for(let i=k;i<124;i++)for(let j=k;j<124;j++)if(T[i][j]){
      const v=T[i][j]%5?0:1;
      if(v<r){x=i;y=j;r=v;if(!r)break outer;}
    }
    if(r===2)break;
    ++ans[r];[T[x],T[k]]=[T[k],T[x]];
    for(let i=k;i<124;i++)[T[i][y],T[i][k]]=[T[i][k],T[i][y]];
    const z=5**r,u=uinv[T[k][k]/z];
    for(let i=k+1;i<124;i++)if(T[i][k]){
      const t=mod(T[i][k]/z*u,25);
      for(let j=k;j<124;j++)T[i][j]=mod(T[i][j]-t*T[k][j],25);
    }
  }
  return ans.join();
}
for(let k=3;k<=6;k++){
  const done=new Set(),seen=new Map();
  for(const q of choose(3,k-3)){
    const o=sym(q);if(done.has(o))continue;done.add(o);
    const K=key(q),s=smith([0,1,2,...q]);
    if(seen.has(K)&&seen.get(K)!==s)throw Error("matroid collision");
    seen.set(K,s);
  }
  if(done.size!==[1,2,9,50][k-3])throw Error("chart count");
}
const idx=L=>L.map(x=>lookup.get(x.split("").join(",")));
const A=idx(["100","010","001","101","110","112","143"]);
const B=idx(["100","010","001","101","110","114","132"]);
if(mask(A)!==mask(B)||smith(A)!=="13,14"||smith(B)!=="12,16")
  throw Error("seven-direction witness");
```

The bound is specific to rank-three configurations over F₅ (which may also be inflated to a higher-dimensional ambient board). It is not a claim about all ranks over F₅ or a geometric formalism for absolute shtuka.

Archive lenses: [the mixed Smith-clock hierarchy](./kaczynski_cycle_clock_smith_power_marginal_hierarchy_20261212.md) motivates retaining one extra cycle mark rather than all coordinates; [the projective Paley four-set split](./kaczynski_golay23_projective_four_set_split_prime_quartet_20261212.md) similarly distinguishes an ordinary permutation parity from a projective determinant sign; [the 89/11 integral frame](./absolute_golden_11_89_square_frame_trace_jets_20261209.md) warns that existence of matching local matrices does not yet give one common arithmetic lift.
