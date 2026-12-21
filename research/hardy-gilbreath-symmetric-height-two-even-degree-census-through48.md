# Symmetric overflow two: exact even-width census through 48

This complements [the odd-width obstruction at 35](https://github.com/eliottcassidy2000/abstract-structures/blob/272eb518c2e1df9f54c7bcb8561b031326533045/concepts/marked-path-jet-comparison/gilbreath-symmetric-height-degree-prime-gap-and-35.md) and extends [Euler's even search through 36](https://github.com/eliottcassidy2000/math/blob/d759a7c103b249d94e62a624f60bc0fdb2f0d8e3/research/euler-symmetric-omission-height-two-degree-census-35.md). For every even k=2,4,...,48 the smallest degree of a symmetric height table with binary proper weights and final height 2 is exactly k−1. The numbers of degree-(k−1) tables, in that order, are
```
1, 1, 1, 3, 1, 1, 7, 1, 1, 3, 1, 25, 3, 1, 1, 3, 65, 1, 19, 1, 1, 67, 1, 2049
```
For example width 48 has 2,049 optima, none of degree 46 or lower. Exactly one optimum at each listed width has reflection symmetry on the **interior** weights 1 through k−1: it has a zero at weight 0 and ones at all proper positive weights. Every other optimum is paired with another by interior reflection, keeping weights 0 and k fixed. These are abstract tables, not observations about realized deletions of primes.

## Three-state enumeration of the top equation

Write k=2m and denote the proper values by b_j. At interior pair j,k−j the top difference sees only e_j=b_j+b_(k−j), with signed coefficient (−1)^j C(k,j). The states e_j=0,1,2 have multiplicity 1,2,1. Thus the top equation is
```
2 + b_0 + (−1)^m C(k,m)b_m + sum_{1<=j<m}(−1)^j C(k,j)e_j = 0.
```
Split the ternary pairs into halves and match their integer sums. Count solutions at the top equation with their multiplicities; only for those matches unpack the orientations to test the (k−1)st difference. Reflection fixes precisely the matches without an e_j=1. The universal upper witness b_0=0, all other proper b_j=1 has top difference zero by the alternating binomial sum and its next difference equals 1, so the same k−1 upper bound holds at every even width. The exclusion of simultaneous cancellations here is finite.

## Replay
```js
const expected=[1,1,1,3,1,1,7,1,1,3,1,25,3,1,1,3,65,1,19,1,1,67,1,2049];
for(let k=2;k<=48;k+=2){
 let A=[1n],B=[1n];for(let j=1;j<=k;j++)A.push(A[j-1]*BigInt(k-j+1)/BigInt(j));
 for(let j=1;j<k;j++)B.push(B[j-1]*BigInt(k-j)/BigInt(j));
 const m=k/2,n=(m-1)>>1,L=new Map(),sg=i=>i%2?-1n:1n;
 const C=Array.from({length:m-1},(_,i)=>sg(i+1)*A[i+1]);let cnt=0,pal=0,low=0;
 function go(i,j,s,x,w,cb){
  if(i===j){cb(s,x,w);return;}
  for(let e=0;e<=2;e++)go(i+1,j,s+BigInt(e)*C[i],x+e*3**i,w*(e===1?2:1),cb);
 }
 go(0,n,0n,0,1,(s,x,w)=>{let a=L.get(s);if(!a)L.set(s,a=[]);a.push([x,w]);});
 function expand(i,x,d){
  if(i===m-1){if(d===0n)low++;return;}
  const j=i+1,q=k-j,e=Math.floor(x/3**i)%3;
  for(let a=0;a<=1;a++){
   const b=e-a;if(b<0||b>1)continue;
   expand(i+1,x,d-sg(j)*(BigInt(a)*B[j]+BigInt(b)*B[q]));
  }
 }
 go(n,m-1,0n,0,1,(s,x,w)=>{
  for(let a=0;a<=1;a++)for(let h=0;h<=1;h++){
   const list=L.get(-2n-BigInt(a)-sg(m)*BigInt(h)*A[m]-s);
   if(list)for(let [y,v] of list){
    cnt+=w*v;if(w*v===1)pal++;
    expand(0,x+y,-BigInt(a)-sg(m)*BigInt(h)*B[m]);
   }
  }
 });
 if(cnt!==expected[k/2-1]||pal!==1||low!==0)throw Error([k,cnt,pal,low]);
}
```
