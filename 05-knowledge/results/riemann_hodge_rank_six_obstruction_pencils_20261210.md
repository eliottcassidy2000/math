# Rank-six Hodge obstruction pencils have nine exact splitting-support profiles

2026-12-10. The [basis-free exterior relation space](riemann_hodge_brauer_exterior_codimension_four_20261210.md) and [single-word Grassmann bound](https://github.com/eliottcassidy2000/math/commit/2f69876ce0c2b5bc9591f47f1320c09ade34ca51) yield a sharper multi-obstruction test. Here the defect is the integral codimension-four defect of an independent conic basis of a Brauer space \(B\) over a complex surface. Put \(L=A_B^\perp\), the dual of that defect, identified with \(\Lambda^{r-4}B\). For any subspace \(M\subset L\), a four-space \(W\) must have common splitting index four whenever its wedge pairs nontrivially with some element of \(M\). Thus every support below is a set of *forced* index-four spaces, not a prediction that all other spaces have index two.

## Two independent witnesses are not two independent charges

At Brauer rank six, a nonzero element of \(L\) is a bivector, or an alternating form on \(B^*\). Its ranks 2, 4, 6 give support sizes 256, 320, 336 respectively. For completeness, the complement-dual two-planes are counted by ordered pairs of covectors with form value one; there are \((64-2^{6-s})32\) such pairs in rank \(s\), and each two-plane gives six pairs. This is the binary instance of the standard [Grassmann code weight spectrum](https://www.researchgate.net/profile/Dmitrii-Nogin-2/publication/245681409_Codes_associated_to_Grassmannians/links/00b7d53c7b444ea3fc000000/Codes-associated-to-Grassmannians.pdf).

A two-dimensional pencil has three nonzero members. At each four-space in its union support exactly two of the three evaluate to one. Consequently the whole union has half the sum of the three individual weights. The following list is exact for abstract pencils in \(\Lambda^2\mathbb F_2^6\). It does not assert arithmetic realization of every pencil by a conic family.

| Ranks of three nonzero members | Forced four-spaces | Number of abstract pencils |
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

If both witnesses come from complementary generic-fiber index tests (so both are plane wedges), they force **384** four-spaces if the witness planes meet in a line, **416** if they are disjoint. The sum of the two wedges has rank two in the first case, four in the second. Thus fewer than 416 bad four-spaces preclude two disjoint witness planes. If the defect rank is at least two and there are 384–415 bad four-spaces, the defect is exactly rank two and its three witness bivectors are all decomposable; the three marked planes share a line in a common three-space. This last claim refers to exterior witnesses, not to the assertion that all three arise from complementary function-field tests.

## General dimension and rigidity

For any binary \(j\)-dimensional obstruction subspace \(M\), each supported coordinate is read as one by precisely \(2^{j-1}\) of its elements. Its support is therefore \(2^{1-j}\sum_{m\in M\setminus0}\operatorname{wt}(m)\). At rank six this gives lower bounds **256, 384, 448, 480, 496** for defect ranks at least **1, 2, 3, 4, 5**, respectively. These are the corresponding initial [higher Grassmann weights](https://www.math.iitb.ac.in/~srg/preprints/Lweights_abs.html) as abstract coding bounds. In the present application, at equality the arithmetic bad set is exactly the support of a subcode of decomposable bivectors.

For clarity, such a decomposable subspace is either contained in \(a\wedge B\) for a fixed line \(a\), or in \(\Lambda^2 C\) for a fixed three-space \(C\). Indeed, two associated planes must meet or their sum has rank four. If two planes meet on \(a\) and a third does not contain \(a\), that third plane lies in their three-dimensional sum \(C\). Any plane outside \(C\) meets \(C\) in at most one line, which would then have to belong to all three planes, impossible. In particular equality at ranks four or five is necessarily the fixed-line alternative.

At rank **five**, every nonzero four-wedge is a hyperplane normal, and a \(j\)-dimensional defect has support exactly \(32-2^{5-j}\): the zero readouts are precisely the nonzero normals in the common annihilator. This supplies exact support lower bounds of 16, 24, 28, 30, 31 for successive nonzero ranks. At the smallest equality (16 at rank five or 256 at rank six), the index-four spaces are **exactly** the complements of a single recoverable line or plane, respectively. Neither support rigidity nor the numerical bounds alone prove equality of the two arithmetic lattice tests.

## Exact pencil replay

All alternating forms of rank \(s\) are congruent to one block sum of \(s/2\) hyperbolic pairs. Thus fix the first member to that canonical form, enumerate the second, and weight by the number of forms of the first rank. Each pencil is then counted once per ordered basis, six times. This covers every pencil without enumerating a billion ordered pairs.

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
function rank(b){
 const m=Array(6).fill(0);
 for(let k=0;k<15;k++)if((b>>k)&1){const [i,j]=E[k];m[i]^=1<<j;m[j]^=1<<i;}
 let o=0;
 for(let i=0;i<6;i++){let j=o;while(j<6&&!((m[j]>>i)&1))j++;if(j===6)continue;
 [m[o],m[j]]=[m[j],m[o]];for(j=o+1;j<6;j++)if((m[j]>>i)&1)m[j]^=m[o];o++;}
 return o;
}
const r=Array.from({length:32768},(_,i)=>rank(i)), res=new Map();
const pop={2:0,4:0,6:0};for(let t=1;t<r.length;t++)pop[r[t]]++;
let b=0;for(let a=0;a<3;a++){
 b|=1<<E.findIndex(([i,j])=>i===2*a&&j===2*a+1);
 for(let c=1;c<32768;c++)if(c!==b){const s=[r[b],r[c],r[b^c]].sort().join("");res.set(s,(res.get(s)||0)+pop[r[b]]);}
}
const w={2:256,4:320,6:336};
const ans=[...res].sort().map(([s,n])=>[s,[...s].reduce((t,e)=>t+w[e],0)/2,n/6]);
if(ans.some(x=>!Number.isInteger(x[2]))||ans.reduce((n,x)=>n+x[2],0)!==32767*32766/6)throw Error(ans);
console.log(ans);
```
