# Integral coverage coordinates for stacked multiplication masks

**Status: PROVED** for separate readings of exact targets. This consolidates [the seminar's local shell census](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941157803879), its [dyadic correction](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941164038949), and the [CRT measurement-budget observation](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941186734029). It is not a claim about a union mask or a numeric product matrix.

Let M_a[x,y]=[xy=a mod n]. Stack any set of these matrices vertically, keeping each reading separate. There is one integral column-coordinate system for all such stacks, in which the rank of a stack is the cardinality of a union of coordinate sets. In particular every nonzero Smith factor of every stack is 1.

## Shared coordinates

For a prime power p^e, split the columns into capped valuation shells j=0,…,e. The last shell is the zero column. On shell j<e, identify a coordinate y with its unit part modulo p^(e−j). These units have nested partitions by reduction through levels 0,…,e−j, with level 0 a single class. There is an integral basis for the shell, ordered by levels, with the first φ(p^r) vectors spanning the functions constant on level-r classes (use φ(1)=1). Start with the all-one indicator of the shell. At each partition split append the indicators of every child except one; the remaining child is the parent minus their sum. Inductively these vectors span every class indicator at each level. At the leaf level their number equals the shell size, so they form an integral basis.

A nonzero target of valuation s is supported on shells j≤s; on each of these shells its rows span the entire level-(e−s) subspace. This follows by grouping the unit parts of x and y in xy=a: each paired valuation block matches one unit class to one unit class bijectively. The zero target instead spans the shell constants on every shell, including the zero column, by taking successive differences of the nested zero-product rows. Consequently each local target reads an initial segment of basis coordinates separately on each shell.

CRT relabels M_a to a tensor product of the local masks. Taking the tensor product of the shell bases gives one integral basis at modulus n. Each target spans the corresponding Cartesian product of local coordinate subsets, and any stack spans their union. The coordinate sublattice is saturated. More explicitly, unimodular column operations put the row lattice in a coordinate direct summand, whose unit basis vectors can be generated integrally by the stack; this proves the Smith claim.

## Which smallest banks fully recover the input?

At p^e, the essential target valuations are E_p={0,…,e}, omitting e−1 if p=2. Here e labels zero. For a nonzero essential s, shell j=s has full resolution only from s: a lower valuation does not reach the shell, and larger valuations give a strictly coarser partition (zero gives its constant). Choose one basis coordinate newly appearing at the finest resolution; it belongs to exactly that valuation among all local readings. The last nonzero binary shell is the exception: it has only one column, and more generally the entire valuation-(e−1) binary reading lies in the zero reading, since all its level-1 unit classes are constants. For s=e, use the zero column, which belongs only to the zero target.

Tensor those exclusive coordinates. This forces every tuple of essential valuations to appear among the selected targets. Conversely those target tuples cover every tensor basis coordinate because the local banks span fully. Therefore the minimum size is the product of (e+1−[p=2]) over prime-power factors. The number of minimum banks is the product, over essential tuples, of the number of residue labels with that tuple. A tuple contributes ∏_p φ(p^(e−s_p)), with φ(1)=1. In particular modulus 12 needs four targets and has exactly 16 minimum banks. For n=1 interpret the empty tuple as the one available label.

A stack that merely sees every local valuation in projection need not be full rank: joint valuation tuples are the marks that matter. This is analogous to the seminar’s [shared-clock obstruction](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941826142059) only at the level of retaining joint information, not a claim about the graft’s time phases.

## Finite replay

Node.js. Expected 16,380 rank comparisons across every target subset at n≤12 over F₂ and F₃. The rank tests use explicit Gaussian elimination on the original stack.

```js
function factors(n){const fs=[];for(let p=2;p<=n;p++)if(n%p===0){let e=0;while(n%p===0){e++;n/=p;}fs.push([p,e]);}return fs;}
function val(a,p,e){let s=0;while(s<e&&a%(p**(s+1))===0)s++;return s;}
const phi=(p,e)=>e===0?1:(p-1)*p**(e-1);
function features(p,e,a){
 const s=val(a,p,e), ans=[];let offset=0;
 for(let j=0;j<=e;j++){
  const cap=j>s?0:s===e?1:phi(p,e-s);
  for(let b=0;b<cap;b++)ans.push(offset+b);
  offset+=phi(p,e-j);
 }
 return ans;
}
function rank(n,S,q){
 const basis=Array(n).fill(null);let rank=0;
 for(let a=0;a<n;a++)if(S&(1<<a))for(let x=0;x<n;x++){
  const v=Array.from({length:n},(_,y)=>+(x*y%n===a));
  for(let i=0;i<n;i++)if(v[i]){
   if(basis[i]){const c=v[i];for(let j=i;j<n;j++)v[j]=(v[j]-c*basis[i][j]+q*q)%q;}
   else{let u=1;while(u*v[i]%q!==1)u++;for(let j=i;j<n;j++)v[j]=v[j]*u%q;basis[i]=v;rank++;break;}
  }
  if(rank===n)return rank;
 }
 return rank;
}
let checks=0;const minCounts=[];
for(let n=1;n<=12;n++){
 const F=factors(n), maps=[];let optimum=1,count=0;
 for(const [p,e] of F)optimum*=e+1-(p===2);
 for(let a=0;a<n;a++){
  let ids=[0];
  for(const [p,e] of F)ids=ids.flatMap(i=>features(p,e,a).map(j=>i*p**e+j));
  maps.push(ids.reduce((m,j)=>m|(1<<j),0));
 }
 for(let S=0;S<2**n;S++){
  let expected=0,size=0;for(let a=0;a<n;a++)if(S&(1<<a)){expected|=maps[a];size++;}
  expected=expected.toString(2).replaceAll("0","").length;
  for(const q of [2,3]){if(expected!==rank(n,S,q))throw Error([n,S,q]);checks++;}
  if(expected===n&&size<optimum)throw Error("minimum");
  if(expected===n&&size===optimum)count++;
 }
 minCounts.push([n,optimum,count]);
}
console.log({checks,minCounts});
```
