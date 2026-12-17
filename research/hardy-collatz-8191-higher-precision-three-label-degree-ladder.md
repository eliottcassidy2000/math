# The three-label 8,191 lift extends to a 100-rung exact degree ladder

For the [195-point marked Pell seed board](https://github.com/eliottcassidy2000/math/blob/f6a07fb767eb6c62fe18a401eab3df7ca64422e4/research/collatz-8191-square-three-digit-labels-sharp-polynomial-degrees.md), let p=8191 and s=4X²−2N. Require a polynomial mod p^r to return one exact output per chord digit, with the three outputs distinct already mod p. For every **1≤r≤100**, the sharp degree is **195r−78**. Normalizing the first two label residues to 0,1 forces the same third label **7797** at every one of these precisions. Keeping the original digits 4,9,19 costs **195r−39**. In particular the first new cases are **507 vs. 546** mod p³ and **702 vs. 741** mod p⁴. The ladder is a verified finite degree statement, not asserted past r=100. Higher 8,191 precision does not expose another 5-adic digit.

## Lift the domain and impose only the necessary Taylor coefficients

On a fixed marked phase mod 195, a 195-index stride multiplies the signed Pell point by a matrix J=I+pC, with off-diagonal coefficient a unit after extracting p; see the [original p² drift calculation](https://github.com/eliottcassidy2000/math/blob/e1b6da93e45e34fb4214fe61109d72dc256b7dd7/research/ramanujan-collatz-8191-square-sharp-trace-lift-degree-351.md). The raw s-change in one step is a p-unit after division by p on every point of the board. For h=p^k u with p∤u, binomial expansion gives J^h=I+p^(k+1)uC mod p^(k+2), so s differences have exactly valuation 1+v_p(h). This yields every lift of each s residue to every p^r by counting the distinct values across p^(r−1) successive stride indices.

At each representative x, constancy on its full disk means p^j times the jth Hasse derivative is zero mod p^r for 1≤j<r. Necessity follows by evaluating at x+pz for z=0,...,r−1: the resulting Vandermonde determinant is a unit since r≤100<p. The mod-p reduction must therefore agree with the order-r Hermite interpolant.

## Reduce 195 input points to five before interpolating

Let T=L₃₉(s) be the raw [five-valued trace](https://github.com/eliottcassidy2000/math/blob/dd96da3805ae1e85a96d9fc3a450e605970dbe6b/research/collatz-twenty-odd-8191-unsigned-trace-next-five-adic-digit.md), with L recurrence using N². The trace values for groups 0,1,2 (root values 20,45,95 mod 125) are {6411,2392}, {2263,714}, {4602}. The product of T−a over these five values is monic of degree 195 in s and vanishes on the whole distinct board, so T′ is a unit there. Thus the full unique order-r Hermite interpolant is the composition h(T(s)), where h is the order-r interpolant of the *five* trace values. Its degree is exactly 39 deg(h).

For each r in the stated range, the three trace-indicator polynomials have degree 5r−1. The leading coefficient of H₁+tH₂ vanishes at the unique t=7797, leaving degree exactly 5r−2. Adding a common constant and scaling handles all distinct labelings, and the actual digits give t=3, so no leading term vanishes for them. The short replay computes on five nodes and verifies the entire interval.

Existence over the ring costs no extra degree. Lift the optimal mod-p polynomial, then at correction step e=1,...,r−1 add p^e times the unique mod-p board interpolant matching the required residual Hasse derivatives of orders less than r−e at the representatives. Those conditions have degree bound 195(r−e)−1, smaller than 195r−78, and each step preserves the previously fixed digits. The resulting weighted derivatives and representative outputs give exact phase constancy mod p^r.

```js
const p=8191,S=[[6411,0],[2392,0],[2263,1],[714,1],[4602,2]];
const md=x=>(x%p+p)%p;
function inv(x){let a=1,k=p-2;for(;k;k>>=1,x=x*x%p)if(k&1)a=a*x%p;return a;}
function mul(A,B){const C=Array(A.length+B.length-1).fill(0);for(let i=0;i<A.length;i++)
 for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%p;return C;}
function jet(F,x,r){const C=Array(r).fill(0);for(let i=F.length-1;i>=0;i--){
 for(let j=r-1;j>0;j--)C[j]=(C[j]*x+C[j-1])%p; C[0]=(C[0]*x+F[i])%p;}return C;}
const Q=S.map(([x])=>S.filter(([y])=>x!==y).reduce((a,[y])=>mul(a,[md(-y),1]),[1]));
const P=Q.map(()=>[1]);
for(let r=1;r<=100;r++){
 const H=Array.from({length:3},()=>Array(5*r).fill(0));
 for(const [i,[x,l]] of S.entries()){
  P[i]=mul(P[i],Q[i]);const A=jet(P[i],x,r),W=[inv(A[0])];
  for(let j=1;j<r;j++){let z=0;for(let k=1;k<=j;k++)z=(z+A[k]*W[j-k])%p;W.push(md(-z*W[0]));}
  let h=[W.at(-1)];for(let j=r-2;j>=0;j--){h=mul(h,[md(-x),1]);h[0]=(h[0]+W[j])%p;}
  const G=mul(P[i],h);for(let j=0;j<G.length;j++)H[l][j]=(H[l][j]+G[j])%p;
 }
 if(H.some(F=>!F.at(-1)))throw Error("indicator degree "+r);
 const t=md(-H[1].at(-1)*inv(H[2].at(-1)));
 const F=H[1].map((a,i)=>md(a+t*H[2][i]));
 if(t!==7797||F.at(-1)||!F.at(-2))throw Error("sharp combination "+r);
 for(const [x,l] of S)
  if(jet(F,x,r).join()!==[[0,1,t][l],...Array(r-1).fill(0)].join())throw Error("jet "+r);
}
```
