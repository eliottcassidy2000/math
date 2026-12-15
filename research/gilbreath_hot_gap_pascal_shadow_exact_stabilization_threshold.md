# Large Gilbreath gaps: exact Pascal shadow and sharp stabilization

The [actual-prime nonuniform cooling and hot-edge collision](https://github.com/eliottcassidy2000/math/blob/382204e53c0ba4ddc1037e1b6ef744ff79fc7099/research/gilbreath_actual_prime_nonuniform_cooling_and_two_hot_edge_collision_20261215.md) uses one-sided edges. This note follows any finite collection of equally high spikes through **interior** collisions. The linear edge budget need not continue to hold there.

Mark sites of the initial tape whose height is a common variable M; leave other heights fixed nonnegative integers. Form the binary array from the marks by XOR at each fold. In parallel compute a nonnegative numerical residual array: on a marked initial site put residual zero, and on the other sites put their supplied heights. At a gate with the two parent bits equal, take the absolute difference of their residuals. At a gate with the bits different, **add** the two residuals. Denote the resulting residual at a cell by c, and set T to the maximum residual among marked cells over the whole finite triangle (zero if none).

**Theorem.** For all M≥T every unmarked cell has height c and every marked cell has height M−c. Moreover T is the smallest M for which these particular simultaneous affine formulas hold across the whole triangle.

**Proof.** The marks update by XOR. Two marked parents have the same M term, which cancels. Two unmarked parents take their usual difference. With one marked parent the gate reads |M−c_1−c_2|, which equals M−(c_1+c_2) exactly in the stipulated regime. This proves the formulas inductively. If M<T, some predicted marked height is negative and no full-array equality is possible. The equality case can give a zero marked height; a mark is a coefficient of M, not necessarily a positive actual entry. Individual apexes can accidentally agree below T, so this is a simultaneous threshold, not a minimal one-apex threshold.

Thus the slope in M is a Pascal read of the initial spike mask; the paid loss is a separate local integer read. Interior cancellations of large entries can create new unmarked drivers above the original background cap. For a right-edge spike with the other k heights ≤B, no such generated driver appears on its route, and the known kB bound still holds.

## A sharp counterexample to extending the edge bound to the interior

At depth 12 take the tape
```
(0,0,0,0,M,1,0,0,0,0,0,1,1).
```
The spike is at address 4, a submask of 12, so the apex is marked. The exact stabilization threshold is 13 and the apex is M−13 for M≥13, despite the other leaves being at most 1. At depth 8 a canceled pair has residual 4, which shows why a driver bound based only on the original background fails. Direct exhaustion of binary backgrounds of lengths through 12 (apex depths through 11) finds no marked violation of d·B for a single spike at B=1. The example is an integer tape, **not** a new consecutive-prime claim. Adding a common constant to the full input leaves all folded rows unchanged, so a positive input tape is equally possible.

The [top-height hull law](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) motivates keeping coefficients and heights separate, the [shared-middle screen](https://github.com/eliottcassidy2000/math/blob/2eb90ac74c7a161cd93e5e16fa8fa350326448ad/research/gilbreath_shared_middle_two_fold_centered_screen.md) warns against treating the two debts at a collision as independent, and the [mixed-Witt return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) tracks the analogous loss when only a visible carrier is kept. No conclusion about the prime-2 wall follows.

Replay includes the threshold witness and 4,000 seeded multiple-spike windows checked against dense folding above the threshold; the second block checks the earliest binary violation.

```js
console.log((()=>{
function signed(A,mask){
 let C=A.slice(),b=mask.slice(),T=0, rows=[];
 while(C.length>1){
 const V=[],P=[];
 for(let j=0;j+1<C.length;j++){
   let v=b[j]^b[j+1],x=v?C[j]+C[j+1]:Math.abs(C[j]-C[j+1]);
   if(v)T=Math.max(T,x);
   V.push(x);P.push(v);
 }
 rows.push([Math.max(0,...V.filter((_,i)=>P[i])),Math.max(0,...V.filter((_,i)=>!P[i]))]);
 C=V;b=P;
 }
 return {T,rows,at:C[0],hot:b[0]};
}
const A=[0,0,0,0,0,1,0,0,0,0,0,1,1],P=A.map((_,i)=>+(i===4));let E=signed(A,P);
let seed=899;function rand(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%n;}
let count=0;
for(let s=0;s<4000;s++){
 let t=2+rand(55),A=Array.from({length:t},()=>rand(12)),P=A.map(()=>+(rand(7)===0));
 A=A.map((a,i)=>P[i]?0:a);
 let w=signed(A,P),x=A.map((a,i)=>P[i]?w.T+5:a),b=P.slice();
 while(x.length>1){x=x.slice(1).map((a,i)=>Math.abs(a-x[i]));b=b.slice(1).map((a,i)=>a^b[i]);}
 if(x[0]!== (w.hot?w.T+5-w.at:w.at)||b[0]!==w.hot)throw Error("shadow");
 count++;
}
return {witness:E,count};
})());
console.log((()=>{
const M=10000000;let res=[];
for(let B=1;B<=4;B++){let first=null;
for(let d=1;d<=16 && !first && (B+1)**d<=300000;d++){
 for(let i=1;i<d&&!first;i++)if((i&d)===i){
   for(let s=0;s<(B+1)**d;s++){let q=s,A=[];for(let j=0;j<=d;j++){if(i===j)A.push(M);else{A.push(q%(B+1));q=Math.floor(q/(B+1));}}let a=A.slice();for(let l=a.length-1;l>0;l--)for(let j=0;j<l;j++)a[j]=Math.abs(a[j+1]-a[j]);if(M-a[0]>d*B){first={B,d,i,A,debt:M-a[0]};break;}}
 }
}
res.push(first??{B,none:true});}
return res;
})());
```
