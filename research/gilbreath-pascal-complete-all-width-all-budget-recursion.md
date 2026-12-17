# Exact all-width, all-budget recursion for marked Pascal support

Let F(n,k) be the least nonzero output support on the binary-subset prefix of width n, among coefficient vectors with constant 1 and at most k nonzero terms. Set F(n,0)=∞ and F(1,k)=1 for k≥1. The [exact even-width formula](https://github.com/eliottcassidy2000/math/blob/e732a1a11ff324c2fba59d9c67ab8d67643cd397/research/gilbreath-pascal-exact-low-bit-recursion-dyadic-holes.md) extends to the following **complete recursion over every field**:
```
F(2n,k)   = min(F(n, floor(k/2)), 2 F(n,k)).
F(2n+1,k) = min(F(n+1−(k mod 2), floor(k/2)), F(n,k)+F(n+1,k)).
```
Both arguments in the odd-width line have smaller width. The parity of the **budget**, not just the width, tells whether the longer half can hide a final coefficient. With memoization there are at most two width states and at most O(log k) halved-budget states at each depth. Thus the value takes O(log n · (1+log k)) integer-state operations, without searching supports. The proof also produces an optimal polynomial recursively. In particular the optimum is independent of the field.

## Odd-width lower bound

Write the polynomial as A+x₀B in the lowest bit, so the even-address sheet of length n+1 reads A and the odd-address sheet of length n reads A+B restricted there. A has constant 1. Let b=floor(k/2).
 
* If A uses at most b terms, the first sheet alone costs at least F(n+1,b), which is no smaller than the proposed first branch.
* Otherwise, if B has nonzero constant, its normalized zeta values on width n are proportional to the difference of the observed sheets. Their support is at most the sum of the two observed supports. At odd k, B has at most b terms; at even k, at most b−1. In the latter case F(n,b−1)≥F(n+1,b): extend any width-n witness by at most one extra coefficient at new index n so the new output at index n vanishes. Earlier outputs are unchanged because no earlier index contains n.
* If B has zero constant, both observed sheets retain apex one and use at most k coefficients apiece, so their total weight is at least F(n,k)+F(n+1,k).

## Attainment of both branches

For the first branch at even k, take a width-(n+1) witness using at most b terms and cancel its restriction in the shorter sheet with B=−A|_[0,n). For odd k, start instead with a width-n witness using at most b terms, take B to be its negative, and spend at most one extra unpaired coefficient at index n in A to force its last output to zero. The total spend is at most 2b+1.

For the second branch, a single polynomial is optimal at both widths n and n+1 for the same k. Indeed the optima differ by at most one (extend a width-n polynomial with zero new coefficient). If the values agree, any width-(n+1) optimum restricts optimally; if they differ by one, the zero extension of a width-n optimum is optimal on both. Take this common witness as A and set B=0.

The final even-address coefficient is a physical reserve, not another reading of the shorter sheet. The proof keeps the marked apex, the shared inverse on the common prefix, and the single unpaired address separate. This is a full solution of the local support-count problem, not of Gilbreath’s conjecture or the integer absolute-difference lift.

~~~js
const memo=new Map();
function F(n,k){
 if(k<=0)return Infinity;
 if(n===1||k>=n)return 1;
 const key=n+','+k;
 if(memo.has(key))return memo.get(key);
 const m=Math.floor(n/2), b=Math.floor(k/2);
 const z=n%2===0?Math.min(F(m,b),2*F(m,k))
 :Math.min(F(m+1-(k%2),b),F(m,k)+F(m+1,k));
 memo.set(key,z);return z;
}
if(F(13,5)!==3||F(31,6)!==8||F(121,15)!==9||F(124,15)!==12)throw Error("check");
for(let w=1;w<=20;w++){
 const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
 const columns=Array(w).fill(0);
 for(let i=0;i<w;i++)for(let j=0;j<w;j++)if((i&j)===i)columns[i]|=1<<j;
 const B=Array(w+1).fill(Infinity), v=new Int32Array(1<<(w-1));v[0]=columns[0];
 for(let m=0;m<v.length;m++){
  if(m){const l=m&-m;v[m]=v[m^l]^columns[1+Math.log2(l)];}
  const j=1+pop(m);B[j]=Math.min(B[j],pop(v[m]));
 }
 for(let j=1;j<=w;j++){B[j]=Math.min(B[j], B[j-1]);if(B[j]!==F(w,j))throw Error(w+','+j);}
}
~~~
