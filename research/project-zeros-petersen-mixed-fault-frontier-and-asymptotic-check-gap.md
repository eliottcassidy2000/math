# Petersen fault budgets through distance eight, and a persistent XOR penalty

In the [Petersen observer](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md) keep the original five physical columns, optionally also the sixth balance column. Append individually faultable Boolean checks, either arbitrary functions of the true row or all XORs of physical flags. Check outputs are generated before the report faults; this does not model corruption of an upstream sensor feeding all checks. The minimum number appended to obtain distance d is:

| d | Six physical + Boolean | Six physical + XOR | Five physical + Boolean | Five physical + XOR |
|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 3 | 4 |
| 4 | 3 | 4 | 4 | 5 |
| 5 | 4 | 7 | 5 | 8 |
| 6 | 5 | 8 | 6 | 9 |
| 7 | 8 | 9 | 9 | 10 |
| 8 | 9 | 10 | 10 | 11 |

The d=3 line is the [previous one-fault result](https://github.com/eliottcassidy2000/math/blob/f16f6f9a11b53d33966d06867923911d32c531fb/research/project-zeros-petersen-physical-and-xor-fault-checks.md); full-six d=5 agrees with the [previous two-fault result](https://github.com/eliottcassidy2000/abstract-structures/blob/f591222a41bcf8cc60cc7549b02feba2f51762d0/concepts/exact-vs-noisy-traces/projective-plane-petersen-flag-xor-vs-nonlinear-repair.md). For t arbitrary wrong reports and e known erasures use d=2t+e+1. In particular the three-lie requirement jumps to 8 Boolean checks (9 if the balance column is missing), rather than extrapolating the one-through-two-lie slope. The two-lie-plus-one-erasure requirements are 5 versus 8 with the balance column present, and 6 versus 9 without it.

## Asymptotic cost is different, not just a small-table artifact

For either retained physical bank, the optimal Boolean budget is (9/5)d+O(1), and the optimal XOR budget is (15/8)d+O(1). Here repeated independent checks are allowed and faults hit individual named reports.

For Boolean checks sum distances over all 45 row pairs. A check separates at most 25 pairs, as an a|(10−a) cut has a(10−a) crossings. The physical distance sum is 125 or 150 (every column has five ones), giving the lower bound. For the upper bound add all 126 unoriented 5|5 partitions of the ten rows: every pair is separated by C(8,4)=70 cuts. Separate arbitrary Boolean reports can implement every cut, because the five physical flags already identify the state. Repeating this fixed block gives the asserted leading coefficient and bounded additive error.

For XOR checks let h be the five-flag difference mask. The set of distinct h over all pairs is exactly the 30 masks excluding 0 and 11111. The sixth bit, if retained, is an affine parity of the other five on these ten states; hence its difference is the parity of h. Sum distances over the 30 distinct masks instead of the 45 physical pairs. Physical contributions sum to 75 (five) or 90 (six). A linear functional is 1 on at most 16 of the 30 masks. For the upper bound take all 15 nonzero linear functionals vanishing on 11111. They descend to a four-dimensional quotient, and every allowed nonzero difference has value 1 on precisely eight of these functionals. Repeat that block. The leading gap is 3d/40 extra checks, or asymptotically a factor 25/24. This lower bound would be invisible if we weighed all physical pairs instead of one representative per mask.

The code construction is an observation/repair result for these ten known states, not a gluing theorem or a claim that arbitrary Boolean queries are available on an actual prime tape.

## Exact replay of the finite frontier

Here the first five bits of each integer spell the five physical flags, and the ten labels are ordered T0,…,T4,U0,…,U4. The next check script tests all witnesses; for an XOR witness the five check-column masks specify its linear map. The two rejection scripts test one less than every reported minimum at d=4,…,8. Smaller widths cannot work because otherwise zero-padding gives a witness at the rejected width.

For Boolean checks the rejection solver leaves a domain of all m-bit labels at each state, intersects with necessary Hamming balls' complements as each state is assigned, and branches over every surviving label. Translation sets the first label to zero; a permutation of check coordinates puts the second assigned label in its weight normal form. The choice of the next state depends only on domain size (and original state index), so these symmetries lose nothing. For XOR checks, the rows require every nonzero source combination except 11111. Enumerate the five check-column masks in sorted order, permitted because the physical contribution depends only on Hamming weight. A simultaneous check-coordinate permutation normalizes the smallest-weight first column to a low-bit mask, which remains no greater than any column of at least that weight. The other column masks must be distinct for d≥4: equal columns would give an original distance-two mask with no check contribution.

```js
(() => {
const T=[3,6,12,24,17,11,22,13,26,21];
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const N=[[1,4,[0,3,0,3,5,3,0,5,5,3]],[1,5,[0,7,8,3,13,11,9,5,4,2]],[1,6,[0,15,17,6,27,23,18,10,9,5]],[1,7,[0,31,97,58,167,125,102,139,140,88]],[1,8,[0,63,195,116,335,249,204,284,275,178]],[0,4,[0,3,0,6,10,7,4,11,1,1]],[0,5,[0,19,9,2,25,15,12,20,21,7]],[0,6,[0,39,18,5,51,31,25,41,42,14]],[0,7,[0,199,177,140,246,63,120,338,331,285]],[0,8,[0,399,354,281,492,127,241,677,662,570]]], L=[[1,4,[3,5,6,9,10]],[1,5,[7,25,42,53,75]],[1,6,[15,51,85,106,150]],[1,7,[31,227,364,437,474]],[1,8,[63,455,729,874,948]],[0,4,[7,11,13,14,19]],[0,5,[15,51,85,106,150]],[0,6,[31,103,171,213,301]],[0,7,[63,455,729,874,948]],[0,8,[127,911,1459,1749,1897]]];
for(const [fl,d,z] of [...N,...L]){
const c=L.some(a=>a[2]===z),x=c?T.map(t=>z.reduce((s,v,j)=>s^((t>>j&1)?v:0),0)):z;
let best=100;const dif=new Set();
for(let i=0;i<10;i++)for(let j=0;j<i;j++){const h=T[i]^T[j];dif.add(h);best=Math.min(best,pc(h)+fl*(pc(h)&1)+pc(x[i]^x[j]));}
if(best!==d || dif.size!==30 ||dif.has(31))throw [d,best];
}
console.log('20 witnesses checked');
})();
(() => {
const base=[3,6,12,24,17,11,22,13,26,21];
const P=Array.from({length:512},(_,n)=>n.toString(2).replace(/0/g,'').length);
function check(m,d,T){const n=1<<m,vals=new Int32Array(10).fill(-1),nr=2000000;let nodes=0;
const rule=Array.from({length:10},(_,i)=>T.map((t,j)=>Math.max(0,d-P[T[i]^t])));
const allow=Array.from({length:n},(_,x)=>Array.from({length:m+2},(_,k)=>{let r=0n;for(let y=0;y<n;y++)if(P[x^y]>=k)r|=1n<<BigInt(y);return r;}));
const full=(1n<<BigInt(n))-1n;const lookup=new Map(Array.from({length:n},(_,i)=>[1n<<BigInt(i),i]));
function pc(x){let n=0;for(;x;x&=x-1n)n++;return n;}
function dfs(S,depth){
 if(++nodes>nr)throw Error("budget"); if(depth===10)return [...vals];
 let i=-1,z=1e9;for(let j=0;j<10;j++)if(vals[j]<0){const k=pc(S[j]);if(k<z){i=j;z=k;}}
 if(!z)return null;
 for(let x=S[i];x;x&=x-1n){const v=lookup.get(x&-x);if(depth===1&&v!==(1<<P[v])-1)continue;vals[i]=v;const U=S.map((s,j)=>vals[j]<0?s&(allow[v][rule[i][j]]??0n):s);const r=dfs(U,depth+1);if(r)return r;vals[i]=-1;}return null;}
const S=T.map(()=>full);S[0]=1n;return {m,d,result:dfs(S,0),nodes};}
for(const [flag,m,d] of [[1,2,4],[1,3,5],[1,4,6],[1,7,7],[1,8,8],[0,3,4],[0,4,5],[0,5,6],[0,8,7],[0,9,8]]){const T=base.map((x,i)=>x+(flag&&i<5?32:0));const result=check(m,d,T);if(result.result)throw result;}
console.log('10 undersized Boolean banks excluded');
})();
(() => {
const P=Array.from({length:16384},(_,n)=>n.toString(2).replace(/0/g,'').length);
function check(m,d,flag){let nodes=0;const pool=P.slice(0,1<<m).map((v,i)=>[v,i]).filter(([v])=>v>=d-1-flag).map(([,i])=>i).sort((a,b)=>a-b);
function dfs(C,S,next){if(++nodes>1500000)throw Error("nodes "+m+" "+d);
if(C.length===5)return C;
for(let p=next;p<pool.length;p++){
const x=pool[p];
if(C.length===0&&x!==((1<<P[x])-1))continue;
 
if(S.every((y,i)=>(i===15&&C.length===4)||P[x^y]+P[i]+1+flag*((P[i]+1)&1)>=d)){const r=dfs([...C,x],[...S,...S.map(y=>x^y)],p+1); if(r)return r;}}
return null;}
return {m,d,flag,cols:dfs([], [0],0),nodes};}
for(const [m,d,f] of [[3,4,1],[6,5,1],[7,6,1],[8,7,1],[9,8,1],[4,4,0],[7,5,0],[8,6,0],[9,7,0],[10,8,0]]){const r=check(m,d,f);if(r.cols)throw r;}
console.log('10 undersized XOR banks excluded');
})();
```
