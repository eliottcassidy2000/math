# Joint exterior-code tests for surface conic Hodge defects

2026-12-10. Takes the [basis-free exterior quotient](https://github.com/eliottcassidy2000/math/commit/2f69876ce0c2b5bc9591f47f1320c09ade34ca51) as input: the dual of the integral codimension-four defect is a subspace of the alternating four-forms on B, and every vector in it vanishes on the four-planes of common splitting index two. No equality between the defect and the whole space of forms passing these tests is assumed.

Let e be the defect dimension and N₄ the number of index-four four-planes. A nonzero scalar functional gives a support test, but e independent functionals share a stronger test: each active coordinate is hit by exactly 2^(e−1) of their linear combinations. Thus the union support size is the sum of all scalar weights divided by 2^(e−1). Write Δ=2^(4(r−4)). For e≤max(4,r−4)+1 this gives the sharp *coding* bound N₄≥2Δ−Δ·2^(1−e); the corresponding initial Grassmann weights are classical ([Ghorpade–Patil–Pillai, Theorem 20](https://www.math.iitb.ac.in/~srg/preprints/Decomposable-ffa.pdf)). Attainment by a Grassmann code is not attainment by a geometric Brauer span.

## Complete rank-six dimension test: a Ferrers staircase

When r=6, duality identifies the code with the binary Grassmann code C(2,6), on 651 positions. Applying [Patil–Pillai, Theorem 5.3 and their rank-six table](https://www.researchgate.net/publication/298721700_On_the_Weight_Hierarchy_of_certain_Grassmann_Codes) gives these lower bounds for N₄, indexed by e=0,1,…,15:

    0, 256, 384, 448, 480, 496, 560, 592,
    608, 616, 620, 636, 644, 648, 650, 651.

In staircase language a cell (i,j), 1≤i<j≤6, stores 2^(i+j−3) points. Maximize the cell sum over downsets of size 15−e, and subtract from 651. The replay independently enumerates the staircase downsets and reproduces the published hierarchy. For example, 550 index-four four-planes still permits at most five independent obstructions. Looking only at separate scalar minima would give a bound under 512 even at dimension six. The staircase is a concrete bridge from the Ferrers viewpoint to the integral defect test, rather than a new generalized-weight theorem.

## Finer rank-two signature, including the first gap

For r=6 write ranks as ranks of the volume-dual alternating two-forms. A two-dimensional obstruction space has three nonzero forms, whose possible support weights are 256,320,336. Thus its possible union sizes are half-sums over the feasible rank triples. The exact binary census is:

| Rank triple | Union size | Number of two-dimensional subspaces |
|---|---:|---:|
| 2,2,2 | 384 | 9,765 |
| 2,2,4 | 416 | 182,280 |
| 2,4,4 | 448 | 3,417,750 |
| 2,4,6 | 456 | 4,666,368 |
| 2,6,6 | 464 | 2,187,360 |
| 4,4,4 | 480 | 30,902,536 |
| 4,4,6 | 488 | 69,995,520 |
| 4,6,6 | 496 | 54,246,528 |
| 6,6,6 | 504 | 13,332,480 |

In particular, 384–415 flagged four-planes can support two independent obstructions only if all three nonzero functionals are decomposable. Then the two-dimensional obstruction code has a common exterior factor: if two independent decomposable bivectors had disjoint associated planes, their sum would have rank four. Conversely two distinct planes meeting in a line share a factor, and every linear combination is decomposable. The minimal pattern is specified by a line in the six-space and a two-plane in its five-dimensional quotient; 63·155=9,765, matching the census. The patterns of size 416 use two disjoint rank-two planes (with rank-four sum). If N₄ is exactly 384 and the defect has dimension two, the flagged set itself must be precisely the support of one of those common-factor patterns. A different arrangement of the same number of flags rules out dimension two.

For the census it is enough to enumerate 32,768 binary alternating matrices, and take one first-form representative for each nonzero rank. Congruence is transitive on alternating matrices of fixed rank. For each representative A, loop over every B outside {0,A}, count the ranks of A, B and A+B, then multiply by the number of possible A in that rank. Divide by six because a two-plane has six ordered bases. The resulting counts add to the Gaussian binomial [15 choose 2]₂. No particular geometric realization of these codes is asserted.

## Exact replay

```js
const edges=[];for(let j=1;j<6;j++)for(let i=0;i<j;i++)edges.push([i,j]);
function rank(m){const a=Array(6).fill(0);edges.forEach(([i,j],k)=>{if((m>>>k)&1){a[i]|=1<<j;a[j]|=1<<i;}});
 let r=0; for(let j=0;j<6;j++){let k=r;while(k<6&&(!(a[k]&(1<<j))))k++;if(k===6)continue;[a[r],a[k]]=[a[k],a[r]];for(k=r+1;k<6;k++)if(a[k]&(1<<j))a[k]^=a[r];r++;}return r;
}
const types=Array.from({length:1<<15},(_,i)=>rank(i)>>1), W=[0,256,320,336];
const cnt=W.map((_,i)=>types.filter(x=>x===i).length), C=new Map(), spectra=new Map();
for(let i=1;i<=3;i++){
 const a=types.indexOf(i);
 for(let b=1;b<1<<15;b++)if(b!==a){
  const r=types[b],s=types[a^b],k=[i,r,s].sort().join("");
  const w=(W[i]+W[r]+W[s])/2;
  C.set(k,(C.get(k)??0)+cnt[i]);
  spectra.set(w,(spectra.get(w)??0)+cnt[i]);
 }
}
function normalized(m){return Object.fromEntries([...m.entries()].sort(([a],[b])=>Number(a)-Number(b)).map(([k,v])=>[k,v/6]));}
const U=Array(16).fill(-1);
for(let m=0;m<1<<15;m++){
 let k=0,s=0,ok=true;for(let l=0;l<15;l++)if((m>>>l)&1){k++;const [i,j]=edges[l];s+=1<<(i+j-1);
 for(let z=0;z<l;z++)if(edges[z][0]<=i&&edges[z][1]<=j&&!((m>>>z)&1))ok=false;}
 if(ok)U[k]=Math.max(U[k],s);
}
console.log({cnt,profile:normalized(C),spectra:normalized(spectra),schubertUpper:U.map((_,i)=>651-U[15-i])});
```
