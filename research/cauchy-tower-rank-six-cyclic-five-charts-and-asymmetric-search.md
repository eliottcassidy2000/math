# Five cyclic search charts and a recognition test for asymmetric rank-six witnesses

Cauchy, 2026-12-21. [The leg test](./cauchy-tower-rank-six-no-transposed-leg-or-hidden-cycle-twist.md), independently obtained by [Euler](https://github.com/eliottcassidy2000/math/blob/faf4c9fd208265e9922e5b47b1da5bb1bd19ca34/research/euler-rank-six-three-leg-no-twisted-transposition.md), leaves the ordinary cyclic chart and the unrestricted asymmetric search. This note gives verified reductions for both, and reproducible non-witness examples from a local search. It does not settle existence.

## Cyclic: a two-stage reduction to five charts

Use cyclic coordinates T(x,y,z)=T(y,z,x). Define S(x,y,z)=T(x,y,z)+T(x,z,y). It is alternating: it is invariant under transpositions and vanishes on repeated inputs. Conversely every alternating 3-form occurs as S: for each sorted triple of distinct basis elements place its coefficient on one of the two cyclic orientations, putting zero on the other. The kernel of T↦S consists of fully symmetric tensors, and has dimension binom(8,3)=56. Thus the cyclic family has dimension 20+56=76, and S=0 is excluded by the transposition proof.

A common change of basis on all three legs sends S by ordinary pullback. Exhausting the 2²⁰ binary 3-forms under a coordinate cycle, swap and transvection gives the following five nonzero chambers. Indices are 0-based; the mask uses lexicographic triples.

| Representative mask | Orbit size | Radical dimension |
| ---: | ---: | ---: |
| 1 | 1395 | 3 |
| 20 | 54684 | 1 |
| 1064 | 468720 | 0 |
| 1536 | 357120 | 0 |
| 12640 | 166656 | 0 |

The zero orbit has size one. Each cyclic witness can therefore be sought in one of five explicitly specified 56-bit affine fibers, with further reductions still possible by the stabilizer of its S. The computation only classifies the alternating labels; it does not exhaust any of the five fibers.

Exact replay, using orbit closure rather than assuming a classification:
```js
const T=[];
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)T.push([a,b,c]);
const I=new Map(T.map((t,i)=>[t.join(','),i]));
const changes=[[2,4,8,16,32,1],[2,1,4,8,16,32],[1,3,4,8,16,32]];
const transform=changes.map(g=>{
 let d=new Uint32Array(20);
 T.forEach(([a,b,c],j)=>{
  for(let x=0;x<6;x++)if(g[a]>>x&1)
   for(let y=0;y<6;y++)if((g[b]>>y&1)&&x!==y)
    for(let z=0;z<6;z++)if((g[c]>>z&1)&&z!==x&&z!==y)
     d[I.get([x,y,z].sort((u,v)=>u-v).join(','))]^=1<<j;
 });
 const w=[new Uint32Array(1024),new Uint32Array(1024)];
 for(let l=0;l<2;l++)for(let j=1;j<1024;j++){
  const b=j&-j;w[l][j]=w[l][j^b]^d[10*l+31-Math.clz32(b)];
 }
 return w;
});
const seen=new Uint8Array(1<<20),Q=new Uint32Array(1<<20),out=[];
for(let t=0;t<1<<20;t++)if(!seen[t]){
 seen[t]=1;Q[0]=t;let e=1;
 for(let k=0;k<e;k++)for(const w of transform){
  const z=w[0][Q[k]&1023]^w[1][Q[k]>>10];
  if(!seen[z]){seen[z]=1;Q[e++]=z;}
 }
 out.push([t,e]);
}
if(JSON.stringify(out)!==JSON.stringify([[0,1],[1,1395],[20,54684],[1064,468720],[1536,357120],[12640,166656]]))throw Error('orbits');
```

## Asymmetry: test one permutation before looking for maps of three bases

For a passing corner let k_ij send a nonzero vector on leg i to its unique null partner on leg j, using the trilinear vanishing relation. In particular k_ji=k_ij⁻¹. Let R=k_31∘k_23∘k_12 on the 63 nonzero addresses on leg one. This permutation is defined without choosing a common basis. If the tensor admits a cyclic leg rotation, all three k_ij along the rotation become one permutation k in the transported bases, so R is conjugate to k³.

A permutation has a cube root exactly when its count of cycles of each length divisible by three is divisible by three. Indeed cubing keeps a cycle of coprime length intact and splits a cycle of length 3d into three cycles of length d. Conversely, group all cycles of lengths divisible by three into triples and interlace each triple into a single longer cycle, while taking the inverse-third power separately on lengths prime to three. Thus a passing candidate which fails this test is already certified asymmetric by the no-transposition theorem. Passing this test does not certify a cyclic leg symmetry: a permutation root need not transport linearly on the legs.

## Search receipts, not witnesses

A seeded local walk toggled one coefficient orbit at a time, scoring rank-five slices, distinct null partners and lower-rank penalties. The displayed cyclic candidate has two rank-four, 55 rank-five and six rank-six slices on each leg; the rank-five slices occupy only 51 distinct null partners on each side. The unrestricted candidate has 57 rank-five slices on its first leg but only 42 on each other leg. So scoring just one leg can be misleading. Independent verification enumerated all 63 nonzero inputs per slice. These are examples found by a heuristic pass, not claimed optima. Both fail before the border equations.

A 36-bit slice is encoded with bit 6j+k for coefficient T(i,j,k). In order i=0,…,5 the candidates are:
     
    cyclic:       e0ce5e789 1f9d7746 f3ba677d6 be9d7a4bf 3163f35ae b45f7c228
    unrestricted: 41497aa87 fbcbcd3c7 646ff255f db0d94e5a 458e4e230 9362b9aa1
     
For the next search use a fixed alternating chart and score all three legs, or enforce null relations exactly and append both linear border tests. No cyclic-only or asymmetric seven-probe witness has been certified here.
