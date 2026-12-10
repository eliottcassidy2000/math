# Full ternary affine plane: the sharp Pfaffian repair costs 3 (2026-12-10)

**Proved, finite exact plus tensor extension.** In the full affine plane over \(\mathbb F_3\), with all four directions and individual line variables, the unsigned switch-tree polynomial is a real linear combination of signed Pfaffian polynomials of coefficient \(\ell^1\) norm **3**, and no smaller norm is possible. In a saturated sector consisting of \(k\) parallel full-plane fibers with fixed quotient tree and lifts, the exact cost is **\(3^k\)**. This strengthens the two-direction fiber bound \((3/2)^k\) of [Euler's sign amplification](https://app.slack.com/archives/C0CR5PHT4LR/p1796928525396609); it concerns *coefficientwise* recovery on the specified sector, not a polynomial-time unsigned count.

## Two-orbit reduction

The 45 affine-plane switch trees are the 36 full parallel classes with one transverse line and the 9 pencils, as in the [unsigned plane census](https://github.com/eliottcassidy2000/math/commit/aed7a3f9aab4e35595aceb10e59cfc7f907ab930). Fix standard cyclic orientations on the 12 lines. By the [signed switch-tree identity](https://github.com/eliottcassidy2000/math/commit/cbfd67e528a0c0260473651eea1010450cfe865b), for any line-sign assignment the two orbit sums are the sums of determinants of their root-deleted star incidence columns, each determinant \(\pm 1\). Let \((A,B)\) record the sums on parallel-class trees and on pencils, respectively.

The exact sign census below proves \(|A|\le12\), and gives \((A,B)=(12,3)\) for mask 201 (direction and line order as in the replay, with point \((x,y)\) named \(x+3y\)). Consequently any recovery must have norm at least \(36/12=3\).

For equality average mask 201 over the affine group. An affine permutation acts on the augmentation lattice of the point module by its permutation sign: the one-dimensional quotient is trivial. It sends each oriented line wedge to the oriented wedge on the image, possibly multiplied by \(-1\). So permuting the coefficient coordinates of one signed vector gives another admissible signed vector, up to a common sign (absorbed into its scalar coefficient). The affine group is transitive on each of the two tree types, independently of orientations. Averaging therefore gives coefficient \(12/36=3/9=1/3\) on every tree. Multiply this average by 3 to recover the exact unsigned polynomial.

The centrally symmetric convex hull in the two orbit-sum coordinates has vertices \((-12,-3),(0,-9),(12,-5),(12,3),(0,9),(-12,5)\). In particular, after absorbing coefficient signs into the vectors, any optimal repair uses only signings with \((A,B)=(12,3)\): equality in the parallel-class bound forces \(A=12\), and along that face no pencil sum exceeds 3. The replay finds 144 distinct such signed vectors. It also checks their negative sets do not form three disjoint sets partitioning the 45 trees. Thus no optimal repair uses just three or four distinct vectors. To see this, write their positive coefficients as \(\alpha_i\), summing to 3; every tree belongs to negative sets of total weight 1. Every vector has a nonempty negative set, so \(\alpha_i\le1\). Three vectors would all have weight 1 and their negative sets would partition. With four positive weights a negative set can involve at most two vectors, and if a pair occurs then the other two weights are 1. The two members of the pair must therefore always occur together as negative vectors, making their sign vectors identical. Merging the pair reduces to the forbidden partition.

## Tensor sharpness

Fix the quotient switch tree and its lifts, and let each saturated plane fiber vary independently over the 45 plane trees. In an integral basis starting with the augmentation lattice of each fiber, the root-deleted switch incidence determinant is block triangular: fiber columns lie entirely in the fiber summands, and the exterior columns project to the fixed quotient incidence columns. Thus the coefficient of a tree factors over fibers up to a fixed overall sign. On the sector where all local trees are parallel-class trees, there are \(36^k\) coefficients and each signed summation has magnitude at most \(12^k\), giving the lower bound \(3^k\). Tensor the coefficientwise plane repairs for the upper bound. Fixed outer switches do not change the norm.

## Exact replay

The following enumeration runs over all four-line sets, detects the switch-tree basis by an exact fraction-free integer determinant, and checks all 4096 orientation masks. The integer operations here stay safely within the exact integer range of JavaScript numbers; only the 45-bit negative sets use BigInt.

```js
const n=9, ds=[[1,0],[0,1],[1,1],[1,2]], LS=[];
for(const [dx,dy] of ds)for(let a=0;a<n;a++){
 const l=[0,1,2].map(k=>(a%3+k*dx)%3+3*((Math.floor(a/3)+k*dy)%3));
 if(a===Math.min(...l))LS.push(l);
}
function det(A){
 let s=1,p=1;const n=A.length;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0;
  if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s}
  const x=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(x*A[i][j]-A[i][k]*A[k][j])/p;
  for(let i=k+1;i<n;i++)A[i][k]=0;p=x
 }return s*A[n-1][n-1];
}
function bits(a){let c=0;while(a){a&=a-1;c++}return c}
const T=[];
for(let m=0;m<4096;m++)if(bits(m)===4){
 const ix=LS.map((_,i)=>i).filter(i=>m>>i&1);
 const E=ix.flatMap(i=>{const [a,b,c]=LS[i];return [[a,b],[a,c]]});
 const s=det(Array.from({length:8},(_,j)=>E.map(([a,b])=>Number(j===b)-Number(j===a))));
 if(s)T.push([m,s,new Set(ix.map(i=>i/3|0)).size===4?1:0]);
}
const pts=new Map();
for(let f=0;f<4096;f++){
 const a=[0,0];for(const [m,s,j] of T)a[j]+=s*(-1)**(bits(m&f)%2);
 if(!pts.has(a.join()))pts.set(a.join(),f)
}
const points=[...pts].map(([a,f])=>[...a.split(",").map(Number),f]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
const cross=([a,b],[c,d],[e,f])=>(c-a)*(f-b)-(d-b)*(e-a);
function chain(ps){const t=[];for(const p of ps){while(t.length>=2&&cross(t.at(-2),t.at(-1),p)<=0)t.pop();t.push(p)}return t.slice(0,-1)}
const h=[...chain(points),...chain([...points].reverse())];

const opts=new Map();
for(let m=0;m<4096;m++)for(const sg of [-1,1]){
  const a=[0,0];let b=0n;
  T.forEach(([t,s,j],i)=>{const z=sg*s*(-1)**(bits(t&m)%2);a[j]+=z;if(z<0)b|=1n<<BigInt(i)});
  if(a[0]===12&&a[1]===3&&!opts.has(b))opts.set(b,[m,sg])
}
const all=(1n<<45n)-1n, rows=[...opts];let triples=0, first;
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
 const [a,x]=rows[i],[b,y]=rows[j];if(a&b)continue;
 const z=opts.get(all^a^b);
 if(z){triples++;first??=[x,y,z];}
}
if(T.length!==45||T.filter(x=>x[2]).length!==9||Math.max(...points.map(p=>Math.abs(p[0])))!==12
 ||!points.some(([a,b,m])=>a===12&&b===3&&m===201)||opts.size!==144||triples)throw Error("bad census");
console.log({trees:T.length,points:points.length,h,optimal_oriented_columns:opts.size,disjoint_triples:triples});

```
