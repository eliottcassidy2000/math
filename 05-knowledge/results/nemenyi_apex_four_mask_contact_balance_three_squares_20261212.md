# Four exact tournament masks: three-square contact balance and the one-contact defect

[Hadamard's four-mask theorem](https://github.com/eliottcassidy2000/math/commit/f991e9fce62d2cd0a3f2824271aaf2d0dc9b6617) gives a shortest fair-mean apex bank on an odd arc-transitive wing and finds a two-square obstruction to requiring two complementary pairs. [Parmenides independently identified](https://app.slack.com/archives/C0CR5PHT4LR/p1797100647251209) the size-balance obstruction and studied its two-wing version. Here the balance is stronger, for each actual named vertex, and the exceptional case still balances all but one contact: **each named vertex is a plus contact exactly twice**, without requiring the entire masks to occur in complementary pairs.

Let the wing have odd order n≥3, constant nonzero symmetric cut weight and zero charge, as in Hadamard's theorem. Then:

* A four-mask bank is exact and balances **every named contact** iff **n≠7 mod 8**. The masks can be distinct.
* If n≡7 mod 8, the exact minimum number of unbalanced named contacts in a four-mask bank is **one**. This one contact can be chosen arbitrarily and appears once, or three times by taking complements. All four masks can again be distinct.
* Consequently the minimum *exact and contact-balanced* budget is 4 or 8 as n is outside or inside the class 7 mod 8. For the stricter complement-paired version the budget is 4 or 8 according to the two-square criterion. For arc-transitive wings the complementary budget is always 8: common outneighbor counts are constant by arc-transitivity, equal to (n−3)/4 by counting transitive triples, so n is 3 mod 4. See [Euler's parallel argument](https://github.com/eliottcassidy2000/math/commit/0888d3ab79cd0b1a5218d9dedde5b76c53cc4e75) and [Kaczynski's version](https://github.com/eliottcassidy2000/math/commit/a6db69a5b0c9b3a2146116decf45891aa82e7d1b). In both statements the lower bound uses Hadamard and Hardy's multiple-of-four obstruction for exact equal-weight banks.

## Why three squares

Let k_i be the four contact-set sizes, and x_i=n−2k_i. Exactness is exactly Σ x_i²=4n. Contact balance requires Σ k_i=2n, so Σ x_i=0. Conversely this identity on the sizes will suffice even for named-contact balance.

Apply the Walsh transform

    W = [ + + + +
          + + - -
          + - + -
          + - - + ].

For four odd x_i summing to zero, the first transform coordinate vanishes, and the other coordinates of Wx/4 are the integers (x_1+x_j)/2 for j=2,3,4. Orthogonality gives n as the sum of their three squares. Conversely if u²+v²+w²=n, take x=W(0,u,v,w). These x_i are odd because n is odd, sum to zero and have squares summing to 4n. Their sizes obey |x_i|≤√(3n)≤n. The [three-square theorem](https://math.dartmouth.edu/~stevefan/papers/On%20Geometric%20Proofs%20of%20Theorems%20on%20Sums%20of%20Squares.pdf#page=6) proves the claimed residue criterion.

For n≡7 mod 8, first find a three-square representation of 4n−1. This is 3 mod 8, so all three roots are odd. Take y=(1,u,v,w), sign the last three roots so Σ y_i≡2 mod 4, then set x=Wy/2. Every x_i is odd, Σ x_i=2, Σ x_i²=4n, and |x_i|≤2√n<n. Hence all four sizes are strictly interior, with total 2n−1. A single omitted plus contact is arithmetically sufficient.

## From sizes to actual masks

Make a loopless multigraph on four vertices, one per mask. An edge is a labeled contact used in the two masks at its endpoints. Any four nonnegative degrees summing to 2e, with maximum at most e, can be realized by e edges: repeatedly subtract one from the two highest positive degrees. Any degree equal to e is among the two chosen, so the same inequality holds with e−1. Thus the balanced sizes give n labeled double-use contacts. In the near-balanced case, first assign the chosen singleton contact to a largest mask, then the remaining degrees are positive, sum to 2(n−1), and individually are at most n−1. Realize these with the other n−1 contacts.

For distinctness, two equal masks could only occur at an isolated pair in the degree graph: their contacts are precisely the parallel edges between them, and no singleton separates them. Both pairs of endpoints have an internal edge. Indeed the near-balanced residual degrees are positive, and in the balanced case two size-zero or two size-n masks would already contribute 2n²>4n to the norm. Swap one edge from each pair for two disjoint crossing edges. The only way to still have equal masks is for the entire edge multigraph to consist of just those two crossing edges, but there are at least three double-use contacts. A singleton never spoils distinctness once the pair-incidence rows are distinct. For the 8-mask upper bound, start with Hadamard's four absolute roots and choose all x_i positive, so the resulting four distinct subsets all have size < n/2; adding their four distinct complements balances every contact.

## The fixed arc-transitive bank also preserves every expected cover count

[Hadamard's universal-bank recursion](https://github.com/eliottcassidy2000/math/commit/5822ff175805f8c5bc78cc86ebde6975bbbd2583) preserves the expected path-cover vector on arbitrary cores with many more masks. The four-mask result preserves the entire vector on each fixed arc-transitive core. For a given slot count, the cover polynomial in contact bits is multilinear of degree at most two: a cover uses at most two incident apex edges. Invariance under vertex and unordered-pair orbits makes the coefficients constant by degree, so the expression is a quadratic in k alone. At all-in and all-out it is equal: covers with singleton apex agree, and otherwise deleting the apex gives the same cover with one marked path, to which the apex attaches at the opposite end. Thus the k-dependence is a scalar multiple of k(n−k), with the same four-mask moment for every slot. This does not allow a further four-mask step after an apex breaks arc-transitivity.

## Paley and archive comparisons

* On Paley(7), four masks can fail balance at exactly one vertex. The replay gives bitstrings 0001010, 1111010, 0110101, 0000101 (vertices 0 through 6, one is apex→vertex), with Hamilton counts 579,579,657,579. The all-128-mask average is 598.5. Complement pairing would be stricter than just fixing the named-contact defect, and also fails at budget four.
* On Paley(27), 27=9+9+9 yields signed sizes (9,−3,−3,−3), i.e. masks of sizes (9,15,15,15) with every vertex balanced twice. But 3 occurs to odd exponent in 27, so two complementary pairs cannot work. This separates contact balance from involution closure even on the 27-vertex wing.
* The square obstruction matches the September [square-double Collatz archive](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/collatz_sqdbl_20260925_foundry.out): positive 2^K−3^L for K≥3 and even L lies in the same excluded residue 7 mod 8. This is the same residue obstruction in a different quadratic model, not a Collatz implication.
* The [Pollock–Ferrers octahedral notes](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/pollock_ferrers_local_moves_20261203/OCTA.md) similarly use a marked residue choice to push a fixed target into a soluble three-square class. Here the exact change is to fix the first Walsh coordinate at 1 instead of 0 in a norm-preserving half-Walsh transform. This resolves the finite mask defect, not any unrestricted Pollock or fixed arbitrary-wing conjecture.

## Exact replay

Constructs distinct named masks for all 511 odd orders 3 through 1,023 and independently counts every path-cover slot and Hamilton paths for all 128 apex masks on Paley(7).

```js
const W=[[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]];
const sum=x=>x.reduce((a,b)=>a+b,0);
const dot=(x,y)=>sum(x.map((a,i)=>a*y[i]));
function three(m){
 for(let a=0;a*a<=m;a++)for(let b=a;b*b<=m-a*a;b++){
  const c=Math.sqrt(m-a*a-b*b);
  if(Number.isInteger(c))return [a,b,c];
 }
}
function sizes(n){
 let u=three(n), x;
 if(u)x=W.map(r=>dot(r.slice(1),u));
 else{
  const v=[1,...three(4*n-1)];
  if(sum(v)%4===0)v[1]*=-1;
  x=W.map(r=>dot(r,v)/2);
 }
 if(x.some(t=>!Number.isInteger(t)||t%2===0||Math.abs(t)>n)||sum(x.map(t=>t*t))!==4*n)throw Error("sphere");
 return x.map(t=>(n-t)/2);
}
function bank(k){
 const rem=[...k], cols=[];
 if(sum(k)%2){
  const i=k.indexOf(Math.max(...k));cols.push([i]);rem[i]--;
 }
 while(sum(rem)){
  const [i,j]=[0,1,2,3].sort((a,b)=>rem[b]-rem[a]);
  if(rem[j]===0)throw Error("degree");
  cols.push([i,j]);rem[i]--;rem[j]--;
 }
 const rows=()=>[0,1,2,3].map(i=>cols.map(c=>+c.includes(i)).join(""));
 let R=rows();
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(R[i]===R[j]){
  const a=cols.findIndex(c=>c.length===2&&c.includes(i)&&c.includes(j));
  const b=cols.findIndex(c=>c.length===2&&!c.includes(i)&&!c.includes(j));
  if(a<0||b<0)throw Error("duplicate without switch");
  const [u,v]=cols[b];cols[a]=[i,u];cols[b]=[j,v];R=rows();
  if(new Set(R).size!==4)throw Error("switch");
 }
 return {cols,R};
}
let checks=0;
for(let n=3;n<=1023;n+=2){
 const k=sizes(n),{cols,R}=bank(k);
 const d=cols.filter(c=>c.length!==2).length;
 if(cols.length!==n||new Set(R).size!==4||d!==+(n%8===7)||R.some((r,i)=>sum([...r].map(Number))!==k[i]))throw Error("bank");
 if(sum(k.map(t=>t*(n-t)))!==n*(n-1))throw Error("mean");
 checks++;
}
const H=[], V=[];
for(let mask=0;mask<128;mask++){
 const square=[1,2,4], dp=Array.from({length:256},()=>Array(8).fill(0));
 for(let j=0;j<8;j++)dp[1<<j][j]=1;
 function arc(i,j){
  if(i===7)return (mask>>j)&1;
  if(j===7)return 1-((mask>>i)&1);
  return square.includes((j+7-i)%7);
 }
 for(let S=1;S<256;S++)for(let i=0;i<8;i++)if(dp[S][i])for(let j=0;j<8;j++)if(!(S>>j&1)&&arc(i,j))dp[S|1<<j][j]+=dp[S][i];
 H.push(sum(dp[255]));
 const covers=Array.from({length:256},()=>Array(9).fill(0));covers[0][0]=1;
 for(let S=1;S<256;S++){
  const first=S&-S;
  for(let T=S;T;T=(T-1)&S)if(T&first){
   const paths=sum(dp[T]);
   for(let j=0;j<8;j++)covers[S][j+1]+=paths*covers[S^T][j];
  }
 }
 V.push(covers[255]);
}
const example=bank(sizes(7)).R;
const reads=example.map(r=>H[sum([...r].map((x,i)=>Number(x)*2**i))]);
if(sum(reads)*32!==sum(H))throw Error("Paley7 direct");
const inds=example.map(r=>sum([...r].map((x,i)=>Number(x)*2**i)));
for(let j=0;j<=8;j++)if(32*sum(inds.map(i=>V[i][j]))!==sum(V.map(row=>row[j])))throw Error("all cover slots");
console.log({checks,example,reads,mean:sum(H)/128,p27:sizes(27),coverMean:V[0].map((_,j)=>sum(V.map(row=>row[j]))/128)});

```
