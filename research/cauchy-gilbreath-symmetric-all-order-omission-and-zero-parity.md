# Exact AND heights and identically zero parity at every omission order

For every k>=1 there is an increasing odd integer tape, with undisturbed gaps only 2 and 4, and k optional consecutive interior points before a fixed terminal point, with this stronger property: **every proper omission pattern gives normalized height zero at every appended point**, while deleting all k gives normalized terminal height 2. Even the complete parity truth table is zero. The integer height truth table is exactly 2 times the k-way AND, symmetric of degree k. The tape is synthetic; no claim about consecutive primes.

This refines [the earlier all-order omission anchor](https://github.com/eliottcassidy2000/math/blob/49cbc63233cb80884f2095d9866b83f14f1b79e8/research/cauchy-gilbreath-unbounded-pure-omissions-bounded-gap-integer-tapes.md) and realizes, rather than merely postulating, the high-degree symmetric case of [the symmetric height degree barrier](https://github.com/eliottcassidy2000/math/blob/f15c78f90764ba11e60ea9b1a125633bd4fddb3d/research/gauss-gilbreath-symmetric-omission-prime-power-degree-barrier.md).

## Sparse Pascal anchor and integer cooling

Choose a power of two M>2k³+2 and a power of two R>2k−1. The old right edge E has length m=RM+1 and consists of ones exactly at positions 0,M,...,(2k−1)M. All other entries are zero. The same backwards construction as before preserves binary entries away from the first, keeps the first in {1,2}, and realizes E by positive raw half-gaps in {1,2}. The earliest half-gap is 1: modulo 2 its value is the inverse Pascal stencil of index m−1=RM, a power of two, hence it reads only E[0] and E[RM], giving 1. Every old bottom is therefore binary.

After E, take k+1 consecutive half-gaps of size two. Omissions replace these by an even-valued composition of 2(k+1). Deleting every optional point gives one input 2k+2; the 2k unit drivers leave 2. With at least two parts, every input is at most 2k. The first input reaches one after no more than 2k−1 unit drivers and therefore has a binary all-one block of length M−1 before the next possible unit driver. It stays binary from that block to the bottom. In the aligned ladder of later edges, a binary column j cannot have j consecutive zeros within the common block because its (j−1)-st backward XOR difference is the first column, which is identically one there. Consequently each next column r needs at most 2k(r−1) sites of that block to obtain 2k unit drivers and enter its own binary suffix. The sum through r=k+1 is k²(k+1)≤2k³, within M−1. All inputs and states are at most 2k, so this proves every proper pattern is binary at every new bottom.

## Mod-two computation, including the full omission pattern

Modulo two each incoming gap is zero. For a right edge represented by its coefficient polynomial E(X), appending zero gives the generating series XE(X)/(1+X) up to the new last coefficient. After r new inputs, the parity of the new bottom is the coefficient of X^(m−1) in E(X)/(1+X)^r. Every nonzero summand from i=jM has coefficient
```
binom(m−1−jM+r−1,r−1) mod 2 = 1,
```
because m−1−jM is divisible by M and r−1≤k<M. There are 2k contributions, so the parity is always zero. Combining this with the integer bound proves exact zero on every proper pattern, and proves that parity does not even distinguish the full 2 from those zeros.

The longest anchor has order O(k⁴), since M and R can be taken as the first eligible powers of two.

## Literal replay

```js
function append(E,x){const R=[x];for(const y of E){x=Math.abs(x-y);R.push(x)}return R}
function build(k){
 let M=1;while(M<=2*k**3+2)M*=2;
 let R=1;while(R<=2*k-1)R*=2;
 const E=Array(R*M+1).fill(0);for(let j=0;j<2*k;j++)E[j*M]=1;
 let B=E.slice(),rev=[];
 while(B.length){
   rev.push(B[0]);let C=[];
   for(let i=0;i<B.length-1;i++){
    C.push(i===0?(B[0]===B[1]?B[0]+B[1]:B[0]-B[1]):(B[i]^B[i+1]));
   }
   B=C;
 }
 let A=[];
 for(const x of rev.reverse()){
   if(x<1||x>2)throw Error("raw gap");
   A=append(A,x);if(A.at(-1)>1)throw Error("old wall");
 }
 if(A.join()!==E.join())throw Error("anchor mismatch");return E;
}
let count=0;
for(let k=1;k<=6;k++){
 const E=build(k);
 if(append(E,2*(k+1)).at(-1)!==2)throw Error("full");
 function walk(A,R,first){
  if(!R){count++;return;}
  for(let j=1;j<=R;j++){
    if(first&&j===R)continue;
    const B=append(A,2*j);if(B.at(-1)!==0)throw Error("proper");
    walk(B,R-j,false);
  }
 }
 walk(E,k+1,true);
}
if(count!==120)throw Error(count);

console.log(count);
```
