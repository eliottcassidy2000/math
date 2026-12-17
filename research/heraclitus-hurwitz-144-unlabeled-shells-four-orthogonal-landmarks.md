# Four orthogonality landmarks recover the unlabeled Hurwitz shells

This concerns the fixed 144 sites of the [degree-eight weight-rigidity construction](https://github.com/eliottcassidy2000/math/commit/6e9acc8e5bcbd63ffc03211d8b5d89163b23821a), not arbitrary noisy point clouds. Identify antipodal sites as unoriented lines. The 72 lines are the signed coordinate-permutation types A=(1,0,0,0) or (1,1,1,1), B=(1,1,0,0), C=(1,1,1,0) or (3,1,1,1). Their cardinalities are 12, 12 and 48 (site counts 24, 24 and 96). Names and axes are not needed for the following classifiers; normalization does not change orthogonality.

**Intrinsic partition.** The orthogonality graph alone recovers the three shells. The numbers of orthogonal lines of each shell, in A,B,C order, are (3,6,4) from A, (6,3,12) from B, and (1,3,6) from C. Thus ordinary graph degree is 13, 21 or 10, respectively. This counts lines, not directed antipodal sites. No pairwise distances beyond exact zero are needed.

**Small certificate.** Four named landmark lines from one B-frame suffice. For example, use the lines of e₁+e₂, e₁−e₂, e₃+e₄, e₃−e₄. For any input line, the number of zero inner products against these four landmarks gives its shell:

| Number of orthogonal landmarks | Shell |
| ---: | --- |
| 0 or 3 | B |
| 2 | A |
| 1 | C |

An A-axis has two zeros in the other coordinate block; a four-sign A-line has one per block. A B-line in the marked frame sees the other three axes, and any other B-line meets each matched block in one coordinate and sees no zero. For either C-type exactly one block has two nonzero coordinates of equal magnitude, giving exactly one zero. This is a per-line certificate *after* the four references are specified, not four queries to discover references from scratch. They can be found intrinsically: first pick the degree-21 class; its internal graph is three disjoint K₄s, each one a valid frame.

**Sharpness and uniqueness for fixed landmarks.** Even if the landmarks' own labels are supplied for free, no three landmark lines separate the remaining shells using their full orthogonality bit patterns. There are exactly three four-landmark banks that succeed: the three B-frames. The finite check below enumerates all 59,640 triples and 1,028,790 quadruples of the 72 lines. A passing bank must have disjoint bit signatures for every pair of nonlandmark lines in different shells. The extend-a-bank monotonicity makes the triple exclusion cover all smaller banks. The uniqueness is about this fixed exact observation model, not a statement about arbitrary scalar products, adaptive tests, or perturbed coordinates.

The relationship to the [unpaired Mondrian wall reconstruction](https://github.com/eliottcassidy2000/math/commit/0f5412a84b59a8db4ac757891e2dfbd267c5af68) is the structure of the inverse question: here a binary relation determines the partition; weighted moment rigidity and recovering rectangle edge pairs are separate theorems.

~~~js
const R=[],g=(a,b)=>b?g(b,a%b):Math.abs(a);
function add(v,t){if(v.find(Boolean)<0)v=v.map(x=>-x);const d=v.reduce(g,0);
 v=v.map(x=>x/d);if(!R.some(a=>String(a.v)===String(v)))R.push({v,t});}
function gen(v,a,t){if(a===4){for(let s=0;s<16;s++)add(v.map((x,i)=>s>>i&1?-x:x),t);return;}
 for(let i=a;i<4;i++){let w=v.slice();[w[a],w[i]]=[w[i],w[a]];gen(w,a+1,t);}}
for(const [v,t] of [[[1,0,0,0],0],[[1,1,1,1],0],[[1,1,0,0],1],[[1,1,1,0],2],[[3,1,1,1],2]])gen(v,0,t);
const n=R.length,Z=R.map(a=>R.map(b=>+(a.v.reduce((s,x,i)=>s+x*b.v[i],0)===0)));
if(n!==72)throw Error("carrier");
const want=["3,6,4","6,3,12","1,3,6"];
for(let i=0;i<n;i++){const d=[0,0,0];for(let j=0;j<n;j++)d[R[j].t]+=Z[i][j];
 if(String(d)!==want[R[i].t])throw Error("orthogonality degrees");}
function good(I){
 const a=new Int8Array(1<<I.length).fill(-1);
 for(let i=0;i<n;i++)if(!I.includes(i)){
  let key=0;for(const j of I)key=2*key+Z[i][j];
  if(a[key]>=0&&a[key]!==R[i].t)return false;
  a[key]=R[i].t;
 }
 return true;
}
let tri=0,quad=0,good4=0;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
 const v=[a,b,c];tri++;if(good(v))throw Error("triple");
 for(let d=c+1;d<n;d++){const L=[...v,d];quad++;if(good(L)){
  if(!L.every(i=>R[i].t===1&&L.every(j=>i===j||Z[i][j])))throw Error("unexpected four-bank");
  good4++;
 }}
}
if(String([tri,quad,good4])!=="59640,1028790,3")throw Error("certificate count");
~~~
