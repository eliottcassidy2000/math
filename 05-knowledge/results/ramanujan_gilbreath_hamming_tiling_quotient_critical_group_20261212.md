# The Hamming tiling quotient has a single 83-primary factor

The [three-block Hamming tiling exchange quotient](https://github.com/eliottcassidy2000/math/commit/7bfb89ba57299e0f79bc60b4f5792aaba3f2bbec) is three 9-cubes glued in a ring at antipodal poles. Its spanning-tree count and full critical group are below. This is the **1,533-vertex tiling quotient**, not the [108-vertex nonagon fill graph with its 233-primary group](https://github.com/eliottcassidy2000/math/commit/b4ade8bf2db65ea294e641176ff0a55d403525b7). The new prime 83 comes entirely from the antipodal resistance of a single cube.

| Prime p | Nonzero exponents e in cyclic factors of order p^e (exponent : multiplicity) |
|---:|:---|
| 2 | 1:360, 2:28, 4:49, 5:78, 6:144, 7:78, 9:3, 11:24 |
| 3 | 1:504, 2:1, 3:1 |
| 5 | 1:377 |
| 7 | 1:107 |
| 83 | 1:1 |

The two-primary row is an exact sparse modular elimination on the literal reduced Laplacian. The odd rows also have a closed calculation.

## Tree order and the pole contribution

Write T for the spanning-tree count of Q₉, F for the number of spanning two-forests separating its poles, and R=F/T for their effective resistance (unit edge resistances). A tree on the quotient uses trees in two cube blocks and a pole-separating forest in the third. Any internal component has to meet a pole to reach the other blocks, so these are all possibilities. Thus the tree count is 3 T²F.

The Walsh eigenvalue on a weight-k subset is 2k. The pole difference vector has Walsh inner product 0 for even k and 2 for odd k, so its resistance is
```
R = (4/512) Σ[k odd] binom(9,k)/(2k) = 83/315,
T = (1/512) · product[k=1..9] (2k)^binom(9,k).
```
This gives **2^2703 · 3^509 · 5^377 · 7^107 · 83** trees. The same decomposition works for any cycle of m two-terminal cubes, giving m T^m R. With separate uniform conductances on the three cube blocks, the tree polynomial is T³R·(t₁t₂t₃)^511·(1/t₁+1/t₂+1/t₃).

## Odd-prime Smith structure from one bordered diagonal

Work over Z_p for odd p, so the Walsh basis and division by two are allowed. Ground one of the three poles. A cube with endpoint potentials u,v has Walsh coefficient sums (u+v)/2 on the even subsets and (u−v)/2 on the odd subsets, using Fourier expansion in the unnormalized Walsh characters. The form of its Laplacian in Walsh coordinates is diagonal, with entries 1024k. The even constraint merely eliminates the free constant-coefficient term. Hence each nonzero even layer contributes three copies of the usual valuations of k.

For the odd coordinates, adjoin one multiplier per cube for its endpoint-difference constraint: the bordered form is stably equivalent to restriction to the constraints, since an odd coefficient of each box has coefficient one in its constraint and can be eliminated with the multiplier as a unit 2×2 block. Alternatively eliminate the two ungrounded pole potentials against two multipliers. The oriented pole incidence has a unit two-row minor (up to powers of two), and the remaining multiplier is the equal flow on all three oriented edges. The resulting matrix is the diagonal of all odd entries d_i=1024k from the three cubes, bordered with an all-one row and column and corner zero.

If every d_i is a unit, the only possibly nonunit factor has valuation v_p(S), where S=Σ 1/d_i. Otherwise choose d_0 of maximal valuation a and use its unit 2×2 bordered block, after first clearing all unit d_i. The remaining positive-valuation block is diagonal plus a constant rank-one matrix whose coefficient has valuation a. Clearing the entries with valuations less than a preserves those valuations and leaves the rank-one coefficient still of valuation a (each Schur multiplier has the form 1 plus a multiple of p in the denominator). After scaling the maximal block by p^a, it is an invertible diagonal plus rank one, so all but at most one of its normalized elementary factors are units. Compared to the original odd diagonal, one maximal exponent a is removed, and another maximal exponent is increased by a+v_p(S), the amount forced by the bordered determinant. The latter statement applies when the original maximum occurs at least twice, as here.

Here S=(3/1024)·21248/315. For p=3, the odd part loses one exponent two and raises a second from two to three; the even k=6 layer supplies 252 more factors of three. For p=5 and 7, the odd part loses just one factor of the corresponding prime with no further increase. At 83 all d_i are units and S has valuation one.

## Exact replay

Build the graph directly from binary cube coordinates with cyclic identification of antipodes. Repeated unit-pivot elimination modulo p^K, then division of the residual block by p, counts all factors at each valuation. The 1,532 factor counts exhaust the grounded dimension, and their determinant valuations agree with the independent tree order. All arithmetic in the supplied replay is exact in JavaScript's safe-integer range.

```js
function cubeRing(d) {
  const n=1<<d, N=3*n-4, edges=[];
  const chart=(part,w)=>!w?part:w===n-1?(part+1)%3:3+part*(n-2)+w-1;
  for(let b=0;b<3;b++)for(let w=0;w<n;w++)for(let j=0;j<d;j++)
    if(!(w>>j&1))edges.push([chart(b,w),chart(b,w|(1<<j))]);
  return {N,edges};
}
function smith(d,p,K){
  const {N,edges}=cubeRing(d), rows=Array.from({length:N},()=>new Map()), cols=rows.map(()=>new Set());
  let m=p**K;
  const put=(i,j,v)=>{
    v=(v%m+m)%m;
    if(v){rows[i].set(j,v);cols[j].add(i);}
    else if(rows[i].delete(j))cols[j].delete(i);
  };
  for(const [a,b] of edges){
    if(a)put(a-1,a-1,(rows[a-1].get(a-1)??0)+1);
    if(b)put(b-1,b-1,(rows[b-1].get(b-1)??0)+1);
    if(a&&b){put(a-1,b-1,-1);put(b-1,a-1,-1);}
  }
  function inv(a){
    let t=0,u=1,r=m,s=a;
    while(s){const q=Math.floor(r/s);[r,s]=[s,r-q*s];[t,u]=[u,t-q*u];}
    if(r!==1)throw Error("nonunit");return (t%m+m)%m;
  }
  const done=new Set(), out=[];
  for(let k=0;k<K;k++){
    let peeled=0;
    while(true){
      let I=-1,J=-1,best=Infinity;
      for(let i=0;i<N;i++)if(!done.has(i)&&rows[i].size<best&&rows[i].size)
        for(const [j,v] of rows[i])if(v%p){I=i;J=j;best=rows[i].size;break;}
      if(I<0)break;
      const R=[...rows[I]], c=inv(rows[I].get(J));
      for(const i of [...cols[J]])if(i!==I){
        const f=rows[i].get(J)*c%m;
        for(const [j,v] of R)put(i,j,(rows[i].get(j)??0)-f*v);
      }
      for(const [j] of R)put(I,j,0);
      done.add(I);peeled++;
    }
    out.push(peeled);
    if(done.size===N)break;
    m/=p;
    for(let i=0;i<N;i++)if(!done.has(i))for(const [j,v] of rows[i]){
      if(v%p)throw Error("valuation");
      put(i,j,v/p);
    }
  }
  return out;
}
const expected={2:[768,360,28,0,49,78,144,78,0,3,0,24],3:[1026,504,1,1],5:[1155,377],7:[1425,107],83:[1531,1]};
for(const p of [2,3,5,7,83]){
  const r=smith(9,p,p===2?22:p===3?4:2);
  if(r.join()!==expected[p].join())throw Error("Smith "+p+" "+r);
}

```
