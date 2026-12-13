# Dyadic shape-ghost repair can be unimodular

[Shannon's dyadic placement collision ideal](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e) and [Euler's finite dimension and scalar repair](https://github.com/eliottcassidy2000/math/commit/f41c9ca0c3d2ee05071a26d7749bd80fd96b159c) work in area-weighted coordinates and describe a rational triangular inverse. In the physical integer multiplicities, there is a choice of exactly the same number of marked reads whose inverse has no denominators.

Let C(X,Y)=Σ c_ij X^iY^j be a signed difference of multiplicities of shapes (2^i,2^j). Matching both unweighted width histograms and the bank's area-weighted projection laws is equivalent over Q to divisibility of C by
 
    H=(X−1)(Y−1) ∏ [2^max(0,m−n) X^n − 2^max(0,n−m) Y^m],

where the product takes each distinct primitive projection ratio (m,n) once. Indeed the area-weighted difference is C(2X,2Y); substitute X/2,Y/2 into the existing collision generator and clear the scalar factors. Every factor is primitive, hence their product is primitive. The entire integer collision lattice is **H Z[X,Y]**: if a rational quotient has minimal common denominator d>1, choose a prime divisor p of d. Reducing H times its cleared quotient modulo p would give the zero polynomial despite both factors reducing nonzero, a contradiction. The reverse implication follows from the same projection equations.

Order monomials by total degree, breaking ties by first exponent. In every direction factor, the highest-degree monomial has coefficient ±1 because the larger exponent has the smaller power-of-two multiplier; equal exponents give unit coefficients on both. The same unit property holds in X−1 and Y−1. Thus the leading monomial X^uY^v of the product has coefficient ±1. Choose the reads at the quotient bidegree rectangle translated by (u,v). Descending in this order, each triangular pivot is ±1. These d reads give a **unimodular** isomorphism on the integer ambiguity lattice. With equal exact bank reports, if the extra shape reads agree modulo any integer M, every shape multiplicity agrees modulo M. This is not a stability bound for noisy original placement reports.

## Smallest exponent chart

On the minimum bidegree box of H the quotient is constant. Splitting the positive and negative parts of ±H therefore gives the fewest blocks and least kept area in that box, even if both masks may contain a common nonnegative part. For ratios (1,1) and (2,1) together the primitive pair needs **seven blocks per side**, has outer size 29×34, and keeps 88 cells. The previous 28-block pair is a fourfold multiple of this primitive relation up to sign. No global optimum over wider exponent charts is asserted.

```js
const key=(i,j)=>i+","+j, coords=k=>k.split(",").map(Number);
const terms=a=>new Map(a.map(([i,j,c])=>[key(i,j),BigInt(c)]));
function mul(A,B){
 const C=new Map();for(const [x,u] of A)for(const [y,v] of B){
  const [i,j]=coords(x),[s,t]=coords(y),z=key(i+s,j+t);
  C.set(z,(C.get(z)??0n)+u*v);
 }return new Map([...C].filter(([,v])=>v));
}
const rank=(x,y)=>x[0]+x[1]-y[0]-y[1]||x[0]-y[0];
function run(D){
 let H=mul(terms([[1,0,1],[0,0,-1]]),terms([[0,1,1],[0,0,-1]]));
 for(const [m,n] of D)H=mul(H,terms([[n,0,2n**BigInt(Math.max(0,m-n))],[0,m,-(2n**BigInt(Math.max(0,n-m)))]]));
 const [u,v]=[...H.keys()].map(coords).sort((a,b)=>rank(b,a))[0],pivot=H.get(key(u,v));
 if(pivot!==1n&&pivot!==-1n)throw Error("not a unit");
 const tally=[0n,0n,0n,0n];
 for(const [k,w] of H){const [i,j]=coords(k);if(w>0n){
  tally[0]+=w;tally[1]+=w<<BigInt(i);tally[2]+=w<<BigInt(j);tally[3]+=w<<BigInt(i+j);
 }}
 for(const [m,n] of [...D,[1,0],[0,1]]){
  const A=new Map(), hist=!m||!n;
  for(const [k,w] of H){const [i,j]=coords(k),r=m*i+n*j;
   A.set(r,(A.get(r)??0n)+(hist?w:(w<<BigInt(i+j))));
  } if([...A.values()].some(x=>x))throw Error("projection");
 }
 const Q=terms([[0,0,2],[1,0,-5],[2,0,4],[0,1,-2],[1,1,3],[2,1,7]]);
 const R=mul(H,Q);
 for(const [i,j] of [...Q.keys()].map(coords).sort((a,b)=>rank(b,a))){
   const w=(R.get(key(i+u,j+v))??0n)/pivot;
   if(w!==Q.get(key(i,j)))throw Error("repair");
   for(const [k,c] of H){const [x,y]=coords(k),l=key(x+i,y+j);R.set(l,(R.get(l)??0n)-w*c);}
 }
 if([...R.values()].some(x=>x))throw Error("remaining discrepancy");
 return tally.map(String).join(",");
}
const z=[run([[1,1]]),run([[1,1],[2,1]]),run([[1,1],[2,1],[1,2]])];
if(z.join(";")!=="3,7,7,14;7,29,34,88;17,146,146,576")throw Error(z);
console.log(z);
```
