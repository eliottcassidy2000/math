# Exact adjacent-comparison fault budgets for sharp five-grams

At width fifteen, pin the two ends and the directed five-gram inventory. To decide the first leading failure, put distinct physical sensors between adjacent entries in the half-gap difference array, fixing their addresses before the record is known. A strict sensor returns [right > left]; a tie-aware sensor returns one of <, =, >. Row 0 is the input; a depth cutoff makes every row up to and including that row available. Compare the [four-gram tie-aware calculation](https://github.com/eliottcassidy2000/math/blob/8065777a0f8a1abb38eb5146816d65933fa2232a/research/gilbreath-width-thirteen-all-tie-aware-local-fault-banks.md). The five-gram problem has a different distance table and a much higher ceiling.

The entries below are the smallest numbers of reads at distances 1, 2, … in order; beyond the last entry the required distance is impossible even with the entire available bank. A distance of 2e+s+1 is required for e wrong reports and s flagged erasures.

| Last row | Strict bits | Tie-aware signs |
| ---: | --- | --- |
| 0 | 3, 6 | 3, 6 |
| 1 | 2, 5, 7, 10 | 2, 4, 6, 8 |
| 2 | 2, 4, 6, 8, 10, 13 | 2, 3, 5, 7, 9, 11, 13, 16 |
| 3 | 2, 4, 5, 7, 9, 11, 13, 16 | 2, 3, 4, 6, 8, 9, 11, 13, 14, 16, 18, 21, 24 |

Thus at row 3 one wrong report costs five strict bits or four tie-aware signs, and one wrong plus one erased costs seven versus six. The number of optimal one-error banks is eleven versus three. For example, (0,5), (1,5), (2,4), (3,3) is an optimal tie-aware one-error bank, with zero-based (row, left-column) coordinates. Raw adjacent reads alone cannot correct one wrong report. The replay classifies every optimal bank for every listed cell, including the higher distances.

## Proof and replay

The [22-template census](https://github.com/eliottcassidy2000/math/blob/08c62da64a90aa56a0140759681c0f770da2de08/research/littlewood-gilbreath-sharp-fivegram-slot-ten-and-xor-fault-law.md) covers every pair with different first failures when wheel starts can be separate. The first fourteen inputs of each template depend on a single unfixed label x, with all other labels fixed at positive integers at most sixteen. Every comparison in rows 0 through R−1 that does not reach the final input is constant for x≥16·2^R+1. In row r each current entry on that ray has an integral affine slope and intercept of magnitude at most 16·2^r, by induction through the absolute fold. A nonzero slope dominates its comparison intercept; when the slope is zero the exact constant sign is retained.

For each small x, at each prime check whether the two prefixes can attain a common residue of their last half-gap that leaves both full words individually admissible. When the given template has more restrictions on the last gap, dropping those restrictions for this test is a relaxation. On the affine ray allow every residue of x at each prime, taking the same representative sign mask whether or not all local choices glue. This gives a finite upper cover of necessary disagreement masks, ignoring final-input-dependent sensors for the upper proof only.

For the lower proof use eleven actual opposite-answer pairs. Check equal pinned records, different integer failure depths, and separate missing residues at every wheel prime through 31 (larger primes cannot be exhausted by one tape's sixteen offsets). Compute all physical comparison addresses on the full tapes, including those that read the last gap. A fixed bank must cover each witness mask at least d times. To enumerate all minimum banks, branch on a deficient mask and add every subset of the size of its deficit; any feasible completion contains one of those subsets. The minimum full-mask size gives the distance ceiling. Every minimum bank surviving the eleven witnesses also passes the upper cover. These are prime-wheel results; they do not assert any consecutive-prime realization or the prime-2 wall.

```js
const T=[{"A":[0,1,2,3,4,1,2,3,4,5,1,2,3,4,1],"B":[0,1,2,3,4,5,1,2,3,4,1,2,3,4,1],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,1,2,3,4,5],"B":[0,1,2,3,4,5,1,2,3,4,1,2,3,4,5],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,1,2,3,4,6],"B":[0,1,2,3,4,5,1,2,3,4,1,2,3,4,6],"V":[1,2,4,8,16,-1,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,2,3,4,1,2],"B":[0,1,2,3,4,5,2,3,4,1,2,3,4,1,2],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,2,3,4,1,6],"B":[0,1,2,3,4,5,2,3,4,1,2,3,4,1,6],"V":[1,2,4,8,16,-1,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,3,4,1,2,3],"B":[0,1,2,3,4,5,3,4,1,2,3,4,1,2,3],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,3,4,1,2,5],"B":[0,1,2,3,4,5,3,4,1,2,3,4,1,2,5],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,3,4,1,2,6],"B":[0,1,2,3,4,5,3,4,1,2,3,4,1,2,6],"V":[1,2,4,8,16,-1,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,4,1,2,3,4],"B":[0,1,2,3,4,5,4,1,2,3,4,1,2,3,4],"V":[1,2,4,8,16,-1]},{"A":[0,1,2,3,4,1,2,3,4,5,4,1,2,3,6],"B":[0,1,2,3,4,5,4,1,2,3,4,1,2,3,6],"V":[1,2,4,8,16,-1,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,3,4,3,4,1],"B":[0,1,2,3,4,3,4,5,3,4,3,4,3,4,1],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,3,4,3,4,5],"B":[0,1,2,3,4,3,4,5,3,4,3,4,3,4,5],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,3,4,3,4,6],"B":[0,1,2,3,4,3,4,5,3,4,3,4,3,4,6],"V":[1,2,4,8,10,-1,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,4,3,4,3,0],"B":[0,1,2,3,4,3,4,5,4,3,4,3,4,3,0],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,4,3,4,3,2],"B":[0,1,2,3,4,3,4,5,4,3,4,3,4,3,2],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,4,3,4,3,4],"B":[0,1,2,3,4,3,4,5,4,3,4,3,4,3,4],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,4,5,4,3,4,3,6],"B":[0,1,2,3,4,3,4,5,4,3,4,3,4,3,6],"V":[1,2,4,8,10,-1,-1]},{"A":[0,1,2,3,4,3,4,3,5,2,3,4,3,5,0],"B":[0,1,2,3,4,3,5,2,3,4,3,4,3,5,0],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,5,2,3,4,3,5,2],"B":[0,1,2,3,4,3,5,2,3,4,3,4,3,5,2],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,5,2,3,4,3,5,4],"B":[0,1,2,3,4,3,5,2,3,4,3,4,3,5,4],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,5,2,3,4,3,5,5],"B":[0,1,2,3,4,3,5,2,3,4,3,4,3,5,5],"V":[1,2,4,8,10,-1]},{"A":[0,1,2,3,4,3,4,3,5,2,3,4,3,5,6],"B":[0,1,2,3,4,3,5,2,3,4,3,4,3,5,6],"V":[1,2,4,8,10,-1,-1]}],ps=[2,3,5,7,11,13,17,19,23,29,31];
const off=w=>{let a=[0]; for(let v of w)a.push(a.at(-1)+2*v);return a};
const ok=(u,P)=>P.every(p=>new Set(u.map(x=>x%p)).size<p);
function read(w,R){let s=[],D=w.length;for(let r=0;w.length;r++){if(w[0]!==1&&D===w.length+r)D=r;let a=w.slice(1).map((x,i)=>x-w[i]);if(r<R)s.push(...a.map(Math.sign));w=a.map(Math.abs)}return [s,D]}
function mask(a,b,R,L=13,sign=false){let A=read(a.slice(0,L),R)[0],B=read(b.slice(0,L),R)[0],m=0n;for(let i in A)if(sign?A[i]!==B[i]:(A[i]>0)!==(B[i]>0))m|=1n<<BigInt(i);return m}
function count(m){let n=0;while(m){m&=m-1n;n++}return n}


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

function addr(L,R){return Array.from({length:R},(_,r)=>Array.from({length:L-r-1},(_,j)=>[r,j])).flat();}
function ext(a,b,p){let A=off(a),B=off(b),U=new Set(A.map(x=>x%p)),V=new Set(B.map(x=>x%p));if(U.size===p||V.size===p)return false;
 for(let y=0;y<p;y++)if((U.size<p-1||U.has((A.at(-1)+2*y)%p))&&(V.size<p-1||V.has((B.at(-1)+2*y)%p)))return true;return false;}
function upper(R,sign){
 const U=new Map(), bound=16*2**R+1, ad=addr(15,R);
 let notTail=ad.reduce((m,[r,j],i)=>j+r+1<14?m|1n<<BigInt(i):m,0n);
 for(let [t,{A,B,V}] of T.entries()){
 const f=(x,y)=>[A,B].map(S=>S.map(i=>V[i]!==-1?V[i]:i===5?x:y));
 const add=x=>{let [a,b]=f(x,1);if(String(a)===String(b))return;let m=mask(a,b,R,15,sign)&notTail;U.set(String(m),[t,x]);};
 for(let x=1;x<bound;x++)if(!V.includes(x)&&ps.every(p=>ext(...f(x,1).map(a=>a.slice(0,14)),p)))add(x);
 if(ps.every(p=>Array.from({length:p},(_,x)=>x).some(x=>ext(...f(x,1).map(a=>a.slice(0,14)),p))))add(bound);
 }
 return U;
}
function minimal(M){return [...M.keys()].map(BigInt).filter((m,_,A)=>!A.some(n=>m!==n&&(m&n)===n))}

const W=[[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2]],[[1,2,4,8,16,2,4,8,16,15,2,4,8,16,2],[1,2,4,8,16,15,2,4,8,16,2,4,8,16,2]],[[1,2,4,8,10,8,10,8,10,9,8,10,8,10,2],[1,2,4,8,10,8,10,9,8,10,8,10,8,10,2]],[[1,2,4,8,10,8,10,8,10,69,8,10,8,10,2],[1,2,4,8,10,8,10,69,8,10,8,10,8,10,2]],[[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1]],[[1,2,4,8,16,2,4,8,16,29,16,2,4,8,16],[1,2,4,8,16,29,16,2,4,8,16,2,4,8,16]],[[1,2,4,8,10,8,10,8,10,44,10,8,10,8,4],[1,2,4,8,10,8,10,44,10,8,10,8,10,8,4]],[[1,2,4,8,16,2,4,8,16,17,4,8,16,2,4],[1,2,4,8,16,17,4,8,16,2,4,8,16,2,4]],[[1,2,4,8,16,2,4,8,16,51,8,16,2,4,8],[1,2,4,8,16,51,8,16,2,4,8,16,2,4,8]],[[1,2,4,8,16,2,4,8,16,21,8,16,2,4,8],[1,2,4,8,16,21,8,16,2,4,8,16,2,4,8]],[[1,2,4,8,16,2,4,8,16,59,16,2,4,8,16],[1,2,4,8,16,59,16,2,4,8,16,2,4,8,16]]];
const E=[[[3,6],[5,1]],[[3,6],[5,1]],[[2,5,7,10],[2,74,13,6]],[[2,4,6,8],[13,50,57,13]],[[2,4,6,8,10,13],[5,26,67,62,15,35]],[[2,3,5,7,9,11,13,16],[29,2,38,187,360,256,52,27]],[[2,4,5,7,9,11,13,16],[15,199,11,46,94,38,6,39]],[[2,3,4,6,8,9,11,13,14,16,18,21,24],[67,24,3,138,2623,84,809,2501,12,14,5,25,7]]];
function rec(w){return JSON.stringify([w.slice(0,5),w.slice(-5),w.slice(4).map((_,i)=>w.slice(i,i+5).join()).sort()]);}
if(T.length!==22||T.some(({A,B,V})=>V.slice(0,5).some(x=>x<1||x>16)||V[5]!==-1||[...A.slice(0,14),...B.slice(0,14)].some(i=>i>5)))throw Error("template");
for(let [a,b] of W)if(rec(a)!==rec(b)||read(a,2)[1]===read(b,2)[1]||!ok(off(a),ps)||!ok(off(b),ps))throw Error("wheel witness");
for(let R=1;R<=4;R++)for(let sign of [false,true]){
 const F=W.map(([a,b])=>mask(a,b,R,15,sign)),G=minimal(upper(R,sign));
 const [K,N]=E[2*(R-1)+Number(sign)];
 if(Math.min(...F.map(count))!==K.length)throw Error("ceiling");
 for(let d=1;d<=K.length;d++){
   const X=solve(F,d,K[d-1]);
   if(X.length!==N[d-1]||X.some(x=>count(x)!==K[d-1]||G.some(m=>count(m&x)<d)))throw Error("classification");
   if(d===1||d===3)console.log(R,sign,d,K[d-1],addr(15,R).filter((_,i)=>(X[0]>>BigInt(i))&1n));
 }
}
```
