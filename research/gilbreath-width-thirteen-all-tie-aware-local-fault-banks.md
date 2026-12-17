# Complete fixed fault budget for tie-aware adjacent Gilbreath reads

At the sharp pinned four-gram width 13, consider the 42 physical comparisons between adjacent entries in rows 0 through 3 of the absolute-difference array on half-gaps. A report is the three-way sign of right minus left; equality is not merged with either inequality. Fix distinct addresses before seeing the pinned record. The task is to identify the first row whose leading entry is not one (or that none fails).

| Required distance | Minimum reads | Number of optimal banks |
| --- | ---: | ---: |
| 1 | 2 | 11 |
| 2 | 3 | 1 |
| 3 | 5 | 7 |
| 4 | 7 | 10 |
| 5 | 9 | 3 |
| 6 or more | impossible | 0 |

To handle e wrong reports and s flagged erasures one needs distance 2e+s+1 between opposite-answer strings of the same record. In particular, keeping ties lowers the [strict-bit one-error cost](https://github.com/eliottcassidy2000/abstract-structures/blob/1fbc39fe08aa2d0d2f032d6b3d6221999cb2d8e8/research/gilbreath-fourgram-sharp-six-fixed-folded-bits-one-error.md) from six to five, enables one wrong plus one erased at seven, and enables two wrong reports at nine. These are faults in reports, not the underlying half-gaps. The unique three-read erasure bank is (1,8), (2,6), (3,4), with zero-based (row, left-column) addresses.

## Lower bound and classification

Two explicit common-wheel pairs (indices 4 and 7 in the replay) have disagreement supports intersecting in exactly one comparison, so distance d requires at least 2d−1 reads. The latter pair has support of size five even on the full bank, ruling out higher distance. Eleven witness pairs suffice to classify all the minimum-size banks, allowing separate legal starts. For each witness the replay checks pinned ends, the sorted four-gram inventory, different failure depths, and the missing residue at each prime through 23 for each tape; larger primes cannot be covered by fourteen offsets. The exact search branches on a still-deficient witness, trying every way to add just the number of its addresses that are still needed. Every feasible completion includes one of those additions, proving exhaustiveness.

## Unbounded upper bound

Use the [twelve marked templates](https://github.com/eliottcassidy2000/math/blob/5e1e3480e582064b4d81a8c0e51fbb7e7b9a0385/research/gilbreath-width-thirteen-one-record-chosen-comparison.md). Their first twelve inputs depend on at most one free positive integer x, with every fixed input at most 16; the shared final value is y. Ignore signs involving y for the upper bound. All retained signs are constant on x≥257: each folded entry is affine on that ray, inductively, with integral slope and absolute intercept at most 16·2^r in row r. An adjacent subtraction in row 3 thus has absolute intercept at most 256. For a nonzero slope the sign is already fixed at 257; for zero slope the exact constant, including a tie, is retained.

For x≤256 screen prime by prime for a residue of the common tail y admitting both tapes, allowing their starting residues to differ. On the ray use the same screen with x also free modulo each prime. The test is necessary, which suffices for the upper bound: extra retained sign masks can only make the search stricter. The fixed template 2 and specialization x=12 of template 6 do not have different answers. Their first twelve heads are all one, and the sets of final values y with last head one agree. Invert the final fold exactly: if the rightmost prefix entry at this stage is c and the output must be z, the possible inputs are c+z and c−z when nonnegative. The replay checks equality of these finite inverse sets, not a tail cutoff. It then verifies every candidate from the eleven-witness search against the entire upper cover. The proof is in the prime-wheel model and does not realize the witnesses as consecutive primes or prove the prime-2 wall.

## Exact replay (JavaScript)

```js
const T=[[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,0]],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,0]],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,0]],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,0,0]],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,0]],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,0,0]]]; 
const ps=[2,3,5,7,11,13,17,19,23];
const off=w=>{let a=[0]; for(let v of w)a.push(a.at(-1)+2*v);return a};
const ok=(u,P)=>P.every(p=>new Set(u.map(x=>x%p)).size<p);
function read(w,R){let s=[],D=w.length;for(let r=0;w.length;r++){if(w[0]!==1&&D===w.length+r)D=r;let a=w.slice(1).map((x,i)=>x-w[i]);if(r<R)s.push(...a.map(Math.sign));w=a.map(Math.abs)}return [s,D]}
function mask(a,b,R,L=13,sign=false){let A=read(a.slice(0,L),R)[0],B=read(b.slice(0,L),R)[0],m=0n;for(let i in A)if(sign?A[i]!==B[i]:(A[i]>0)!==(B[i]>0))m|=1n<<BigInt(i);return m}
function count(m){let n=0;while(m){m&=m-1n;n++}return n}

const W=[[[1,2,4,8,6,12,12,6,12,12,12,6,48],[1,2,4,8,6,12,12,12,6,12,12,6,48]],[[1,2,4,8,6,6,10,8,6,6,6,10,32],[1,2,4,8,6,6,6,10,8,6,6,10,32]],[[1,2,4,8,6,6,6,148728580,8,6,6,148728580,99],[1,2,4,8,6,6,148728580,8,6,6,6,148728580,99]],[[1,2,4,8,10,8,10,8,65865514,8,10,8,223092870],[1,2,4,8,10,8,65865514,8,10,8,10,8,223092870]],[[1,2,4,8,10,8,10,8,9,10,8,10,39],[1,2,4,8,10,8,9,10,8,10,8,10,39]],[[1,2,4,8,10,8,10,8,101985312,10,8,10,223092870],[1,2,4,8,10,8,101985312,10,8,10,8,10,223092870]],[[1,2,4,8,10,8,10,131731028,4,8,10,131731028,223092870],[1,2,4,8,10,131731028,4,8,10,8,10,131731028,223092870]],[[1,2,4,8,16,2,4,8,104110006,2,4,8,22],[1,2,4,8,104110006,2,4,8,16,2,4,8,22]],[[1,2,4,8,16,2,4,8,18,4,8,16,47],[1,2,4,8,18,4,8,16,2,4,8,16,47]],[[1,2,4,8,16,2,4,8,155102662,8,16,2,223092870],[1,2,4,8,155102662,8,16,2,4,8,16,2,223092870]],[[1,2,4,8,16,2,4,8,45,16,2,4,75],[1,2,4,8,45,16,2,4,8,16,2,4,75]]];
function record(w){return JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);}
function heads(w){const h=[];while(w.length){h.push(w.at(-1));w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return h;}
function cleanExtensions(w){let S=new Set([1]);for(let c of heads(w).reverse()){
 let V=new Set();for(let z of S){V.add(c+z);if(c>=z)V.add(c-z);}S=V;
}return [...S].filter(x=>x>0).sort((x,y)=>x-y).join();}
for(let t of [2,6]){
 let [a,b,v]=T[t];[a,b]=[a,b].map(x=>x.slice(0,12).map(i=>v[i]||12));
 if(read(a,4)[1]!==12||read(b,4)[1]!==12||cleanExtensions(a)!==cleanExtensions(b))throw Error("same answer");
}

function ext(a,b,p){let A=off(a),B=off(b),U=new Set(A.map(x=>x%p)),V=new Set(B.map(x=>x%p));if(U.size===p||V.size===p)return false;
 for(let y=0;y<p;y++)if((U.size<p-1||U.has((A.at(-1)+2*y)%p))&&(V.size<p-1||V.has((B.at(-1)+2*y)%p)))return true;return false}
const U=new Map();
for(let [t,[A,B,V]] of T.entries()){
const f=x=>[A,B].map(S=>S.slice(0,12).map(i=>V[i]||x));
const free=[...A.slice(0,12),...B.slice(0,12)].some(i=>!V[i]);
const add=x=>{let [a,b]=f(x);if(String(a)===String(b))return;let m=mask([...a,1],[...b,1],4,13,true);
for(let j of [11,22,32,41])m&=~(1n<<BigInt(j));U.set(String(m),[t,x]);};
for(let x=1;x<=(free?256:1);x++){
let [a,b]=f(x);if(t===2||t===6&&x===12)continue;
if(ps.every(p=>ext(a,b,p)))add(x);}
if(free&&ps.every(p=>Array.from({length:p},(_,x)=>x).some(x=>ext(...f(x),p))))add(257);
}


function solve(F,d,max=12){
 let lim=F.reduce((a,b)=>a|b,0n);const ind=[];for(let j=0;lim>>BigInt(j);j++)if(lim>>BigInt(j)&1n)ind.push(1n<<BigInt(j));
 const cs=F.map(m=>ind.filter(b=>m&b));
 for(let k=d;k<=max;k++){let seen=new Set(),out=[];
 function walk(B,n){if(seen.has(B))return;seen.add(B);let target=null,need=0,best=Infinity;
 for(let i=0;i<F.length;i++){let h=d-count(B&F[i]);if(h<=0)continue;if(n+h>k)return;
 let avail=cs[i].filter(x=>!(B&x));let t=1;for(let j=0;j<h;j++)t=t*(avail.length-j)/(j+1);
 if(t<best){best=t;target=avail;need=h;}}
 if(!target){out.push(B);return;}
 function add(j,h,M){if(!h){walk(M,n+need);return}for(let i=j;i<=target.length-h;i++) add(i+1,h-1,M|target[i]);}
 add(0,need,B);
 }
 walk(0n,0);if(out.length)return out;}
 return [];
}
function desc(m,L){let a=[];for(let r=0;r<4;r++)for(let j=0;j<L-1-r;j++,m>>=1n)if(m&1n)a.push([r,j]);return a;}

const F=W.map(([a,b])=>{
 if(record(a)!==record(b)||read(a,4)[1]===read(b,4)[1]||!ok(off(a),ps)||!ok(off(b),ps))throw Error("witness");
 return mask(a,b,4,13,true);
});
const n=[0,11,1,7,10,3],k=[0,2,3,5,7,9];
for(let d=1;d<=5;d++){
 const B=solve(F,d,k[d]);if(B.length!==n[d]||!B.every(b=>count(b)===k[d]))throw Error("lower "+d);
 if(B.some(b=>[...U.keys()].some(u=>count(b&BigInt(u))<d)))throw Error("upper "+d);
 console.log(d,k[d],B.map(b=>desc(b,13)));
}
if(!F.some(x=>count(x)===5))throw Error("distance ceiling");
if(!ok([...off(W[4][0]),...off(W[4][1])],ps)||!ok([...off(W[7][0]),...off(W[7][1])],ps)
 ||count(F[4]&F[7])!==1||count(F[7])!==5)throw Error("two-witness lower");
```
