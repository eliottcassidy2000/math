# Erdős #7: exact unequal-cap hinge frontier on the 9×5 seed

**Status: PROVED finite duality and FINITE-EXACT frontier.** This gives
a per-stage calculation for the [9×5 seed](erdos7_nine_by_five_exact_hinge_erdos_20261210.md),
not a global distortion budget or proof of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

Use the disjoint 3- and 9-classes, the 5-class, and the optional
15- and 45-classes. The fixed deletions are r=0 mod 3, r=1 mod 9,
and c=0 mod 5. Write z=Z₀−δ for constant tier cap minus the hinge
threshold, and let a,b,c,d,e be arbitrary nonnegative caps on
the movable tiers 3,9,5,15,45. The *exact* maximum conditional
hinge is the maximum of 71 explicit rational linear forms when
z≤0. When z≥0 it is

    z + max{(12a+4b+5c+3d+e)/17, (9a+4b+5c+3d+e)/16}.

The following single finite replay generates the 71 forms and recovers
the two mean profiles. It does not need to enumerate joint placements.

## Dualize the overheated sites, not the rectangle labels

On a survivor mask S, write a general stage load as z+Σ_j w_j 1_{C_j}.
For a board A⊆S define μ_j(A)=max_C |A∩C| over the placements
of one cylinder at tier j. Then the exact maximum hinge sum is

    max_{A⊆S} [ z |A| + Σ_j w_j μ_j(A) ].

Indeed the sum of positive parts equals the maximum of the sum
over a subset of sites. Exchange the two finite maxima, over
placements and subsets. With the subset fixed, each nonnegative
tier coefficient independently asks for its largest intersection.
This is an exact way to retain simultaneous witnesses: all five
maximal intersections are taken against the *same* A. The same
identity applies on arbitrary finite CRT products and nonnegative
tier caps; the earlier simplex reduction handles mixtures.

Now let S₀ be the 20-site board before either optional deletion.
For A⊆S₀, let k=|A| and m be the largest number of sites of S₀
in a 15-cylinder meeting none of A (zero if none). The smallest
mask S⊇A has cardinality

    n(A) = 20 − min(20−k, m+1).

To attain it, make the largest permissible 15-deletion, then
if possible delete a remaining site outside A with the singleton
45. Fewer than this many deletions cannot improve. For fixed A
the numerator above does not depend on S, and a nonpositive
numerator cannot beat the empty subset. Thus for the exact maximum,
it suffices to use the smallest compatible mask and enumerate
just the 2^20 subsets of S₀.

The record (n,k,u,v,w,x,y) represents (zk+au+bv+cw+dx+ey)/n,
where the last five entries are the five maximal intersections.
The replay finds 773 distinct normalized records. For z≤0,
discard a record if another has smaller k/n and larger values
in all five other normalized coordinates (weak inequalities).
There are 71 undominated forms, not a claim that all are exposed
vertices. For z≥0 the optimal A is S, so filter k=n before
retaining the two undominated mean forms. This also explains
why a unit-cap hinge table alone does not encode arbitrary cap deficits.

## Reproduction

Run in Node.js. Gray-code enumeration changes one site at a time.
Records are reduced by their integer gcd, and all comparisons
use exact small integer products. The emitted arrays can be fed
directly into a stage calculation. The verifier checks the earlier
equal-cap knot values in the z≤0 regime.

```js
const slots=[];
for(let r=0;r<9;r++) for(let c=1;c<5;c++) if(r!==1&&r%3!==0)slots.push([r,c]);
const group=Array(3).fill(0),row=Array(9).fill(0),col=Array(5).fill(0),
 cell=Array(15).fill(0),full=Array(15).fill(0);
for(const [r,c] of slots) ++full[5*(r%3)+c];
const g=(a,b)=>b?g(b,a%b):a;
const all=new Map();let k=0;
for(let j=0;j<1<<20;j++){
 const gray=j^(j>>>1);
 if(j){
  const p=31-Math.clz32(j&-j),[r,c]=slots[p],s=(gray>>>p)&1?1:-1;
  k+=s; group[r%3]+=s;row[r]+=s;col[c]+=s;cell[5*(r%3)+c]+=s;
 }
 let m=0;
 for(let t=0;t<15;t++)if(!cell[t])m=Math.max(m,full[t]);
 const den=20-Math.min(20-k,m+1);
 let z=[den,k,Math.max(...group),Math.max(...row),Math.max(...col),Math.max(...cell),+(k>0)];
 const d=z.reduce(g);z=z.map(x=>x/d);
 if(!all.has(z.join(',')))all.set(z.join(','),z);
}
const A=[...all.values()];
function dominates(x,y) {
 if(x[1]*y[0]>y[1]*x[0]) return false;
 for(let j=2;j<7;j++)if(x[j]*y[0]<y[j]*x[0])return false;
 return true;
}
const out=A.filter(y=>!A.some(x=>x!==y&&dominates(x,y)));
out.sort((a,b)=>a[1]*b[0]-b[1]*a[0]||a[0]-b[0]||a[2]-b[2]||a[3]-b[3]);
const B=A.filter(v=>v[0]===v[1]);
const C=B.filter(y=>!B.some(x=>x!==y&&dominates(x,y)));
if(A.length!==773||out.length!==71||C.length!==2) throw Error('frontier count');
const knots=[[1,1,25,17],[2,1,11,17],[28,11,5,11],
             [3,1,5,16],[4,1,1,8],[5,1,1,16],[6,1,0,1]];
for(const [t,q,a,b] of knots){
 const vals=out.map(([d,k,...c])=>b*((q-t)*k+q*c.reduce((u,v)=>u+v))-a*d*q);
 if(Math.max(...vals)!==0) throw Error('unit-cap check');
}
console.log(JSON.stringify({negative:out,nonnegative:C}));
```
