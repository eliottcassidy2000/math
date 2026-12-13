# Sparse hole recovery on the 78,557 residue wheel

The atlas’s [mixed Pascal register](https://github.com/eliottcassidy2000/abstract-structures/blob/2b567173c00620f0dcc25dc91a4b1a8bd515fabc/abstract-concepts/petersen-physical-hamilton-shadow-and-pascal-registers.md) identifies the 4×9 address space. [Ramanujan’s two-clock calculation](https://github.com/eliottcassidy2000/math/blob/8ff508290892345905ffeb05cd445071994541ee/research/ramanujan_sierpinski_78557_signed_gate_rule90_ternary_register_20261213.md) compares a single hole under binary Rule 90 and ternary differencing. Here we identify the exact collision threshold for multiple holes, and separately the observation loss from omitting named divisors.

## Arbitrary Boolean hole masks

Write T for the shift on 36 cells and R=T+T^(-1) over F₂. Its kernel at the first round is the period-two vectors, with minimum nonzero weight 18; at every later round the kernel is the period-four vectors, with minimum weight 9. Indeed R=T^(-1)(1+T)², and x^36−1 has x+1 multiplicity exactly four. Thus two Boolean masks with at most 8 holes each remain distinguishable after one round, but only a guarantee of 4 each survives two or more rounds. Both cutoffs are sharp by splitting a minimum-weight kernel vector between the two masks. If the **exact number of holes is known**, the post-second-round guarantee improves to 8: a difference of equal-cardinality masks has even weight, and the smallest nonzero even-weight period-four vector has two rails and weight 18. Two masks of nine holes can already collide.

For ternary within-rail differencing D=T⁴−1 over F₃, each rail is a 9-cycle. The exact minimum number of holes per mask that first permits a collision, allowing up to that many holes in each of two masks, is:
```
rounds t      1  2  3  4  5  6  7  8  9
collision     9  3  3  3  2  1  1  1  1
```
The minimum kernel Hamming weights are 9,6,3,3,3,2,2,2,1. They are not the same invariant: for a nonzero ternary difference word the least maximum size of the two Boolean supports realizing it is max(number of +1 digits, number of −1 digits).

**Proof of the ternary table.** A single rail has coordinates i=a+3b, 0≤a,b<3. The basis binom(i,j) mod 3 for j=0,...,8 is triangular under evaluation, and forward difference lowers j, including across the three-ternary-digit wrap since the basis functions are periodic mod 9. The kernel of penultimate difference order t is spanned by j<t. Factoring digits by Lucas gives the following shapes. For t=1 it is constant; at 2 an affine function of a; at 3 arbitrary in a (each value repeated thrice). At 4 it is g(a)+cb, with constant slope c. At 5 the slope is affine in a, so a nonzero slope pattern has at least two nonzero slopes, each producing one +1 and one −1 in that column; exactly two are realizable. At 6 slopes are arbitrary and a single nonconstant column gives a balanced pair. No unit spike can lie in the kernel before round nine: D⁸ sends it to the all-ones rail. The latter also bounds the Hamming weight from below by two when t=6,7,8, and the earlier shapes give the other minimum weights. Distinct rails evolve independently, so one-rail minima give the whole-ring minima.

## Omitting entire divisor marks

Fix the seven Selfridge masks with (modulus,residue) (2,0),(4,1),(3,1),(12,11),(18,15),(36,27),(9,3) for primes 3,5,7,13,19,37,73. For each of their 128 omission subsets take the **OR** of the retained guards then complement it to obtain a hole mask. Initially all 128 are distinct because each guard has a private address. After one and two binary rounds there are 108 and 92 signatures; 92 persists forever. Binary recovery is still injective if at most two named divisors were omitted, but not for up to three. At the first step, omitting {7,73} is already indistinguishable from omitting {3,7,73}: their difference is the entire even phase class. After the second step the omissions {13,19,37} and {7,73} agree as well.

Ternary differencing gives 107,97,21,21,21,14,14,14,1 signatures at rounds one through nine. At the second step it already confuses removing 7 with removing 13, and at the third step removing 7 agrees with omitting none. This is not a contradiction of the arbitrary-hole table: a single omitted divisor can create several address holes. It is a named-mark observation test, not a proof of global Sierpiński minimality or a new exponent cover.

## Replay
```js

const bmin=Array(10).fill(99),dmin=bmin.slice();
for(let k=1;k<3**9;k++){
 const x=Array.from({length:9},(_,i)=>Math.floor(k/3**i)%3);
 const u=x.filter(z=>z===1).length,v=x.filter(z=>z===2).length;
 let y=x;
 for(let t=1;t<=9;t++){
  y=y.map((z,i)=>(y[(i+8)%9]-z+3)%3);
  if(!y.some(Boolean)){for(let j=t;j<=9;j++){
    bmin[j]=Math.min(bmin[j],Math.max(u,v)); dmin[j]=Math.min(dmin[j],u+v);
  }break;}
 }
}
if(dmin.slice(1).join()!=="9,6,3,3,3,2,2,2,1"||
   bmin.slice(1).join()!=="9,3,3,3,2,1,1,1,1")throw Error("ternary kernel");
const C=[[2,0],[4,1],[3,1],[12,11],[18,15],[36,27],[9,3]];
function pc(n){let k=0;for(;n;n&=n-1)k++;return k;}
const original=Array.from({length:128},(_,b)=>Array.from({length:36},(_,n)=>+!C.some(([a,c],j)=>!(b>>j&1)&&n%a===c)));
const S={};
for(const p of [2,3]){
 let W=original;
 S[p]=[];
 for(let t=1;t<=(p===2?3:9);t++){
   W=W.map(y=>y.map((z,i)=>p===2?(y[(i+35)%36]^y[(i+1)%36]):(y[(i+32)%36]-z+3)%3));
   const seen=new Map(), r=[0,9];
   for(let a=0;a<128;a++){
     const s=W[a].join("");
     if(!seen.has(s))seen.set(s,pc(a));
     else{
       r[1]=Math.min(r[1],Math.max(pc(a),seen.get(s)));
       seen.set(s,Math.min(pc(a),seen.get(s)));
     }
   }
   r[0]=seen.size;S[p].push(r);
 }
}
if(JSON.stringify(S)!==JSON.stringify({2:[[108,3],[92,3],[92,3]],3:[[107,3],[97,1],[21,1],[21,1],[21,1],[14,1],[14,1],[14,1],[1,1]]}))throw Error(JSON.stringify(S));

```
