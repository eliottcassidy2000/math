# Exact raw line budgets for the 400 two-ply chess openings

The [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md) checked the 400 legal opening pairs and injectivity of the complete parity scan. For individual physical line parities, the sharp identification cost is **14 fixed reads or 10 with feedback**. The probes are ranks, files, and the two diagonal families, not arbitrary XORs of these lines. This is an observer result, not a Nim reduction or a fortress claim.

Use zero-based coordinates. A 14-line fixed bank consists of ranks 1,3,5,7 in ordinary chess notation; diagonals x+y=3,4,7,8,9; and diagonals y−x=−2,−1,0,3,4. An optimal adaptive tree starts with ordinary rank 3 and has 9,121,198,72 leaves at depths 7,8,9,10 respectively. Both encode the occupied-square flips from the initial board; a parity read of actual occupancy differs only by a fixed known constant.

## Exact lower bounds

The difference masks from all unordered pairs are hitting clauses for a fixed bank. Constant and duplicate bipartitions can be dropped, and if one clause includes another, the larger can be dropped. The 36 nonredundant probe positions give 6,280 inclusion-minimal clauses. The search chooses an unhit clause and branches on the first chosen probe in that clause under a fixed order. Disjoint remaining clauses require distinct probes, so a greedy disjoint subfamily gives a safe pruning bound. The 13-read search exhausts its branches.

For feedback, at each state S of still-possible pairs, try each informative probe and recurse on both answer fibers. With b reads left, |S|>2^b is a valid rejection. Memoization changes no recurrence. The search rejects nine reads; replay follows the depth-ten tree for every one of the 400 underlying opening pairs.

A different axis, individual square flips, takes exactly **30 fixed reads**: when one player's move is fixed the other needs [15 square reads](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md), and the two supports are in disjoint rank bands. The two minimal banks can be combined. Constraint names matter: the numbers 30, 14 and 10 measure different physical interfaces, even though all three identify the same opening pair.

## Replay (Node.js)

```js
const M=[];
for(let x=0;x<8;x++)for(const y of [2,3])M.push([[x,1],[x,y]]);
for(const x of [1,6])for(const u of [x-1,x+1])M.push([[x,0],[u,2]]);
const sig=([x,y])=>[y,8+x,16+x+y,38+y-x].reduce((a,b)=>a^(1n<<BigInt(b)),0n);
const one=(m,rev)=>m.reduce((a,[x,y])=>a^sig([x,rev?7-y:y]),0n);
const W=M.flatMap(m=>M.map(n=>one(m,0)^one(n,1)));
const means=[], seen=new Set(), full=(1n<<400n)-1n;
for(let k=0;k<46;k++){
 let h=0n;for(let i=0;i<400;i++)if(W[i]>>BigInt(k)&1n)h|=1n<<BigInt(i);
 if(h&&h!==full&&!seen.has(h)&&!seen.has(h^full)){seen.add(h);means.push([k,h]);}
}
function wt(n){let t=0;while(n){n&=n-1n;t++;}return t;}
const memo=new Map(),plan=new Map();
function solve(S,d,c){
 if(c===1)return true;if(c>(1<<d))return false;
 const key=S+"/"+d;if(memo.has(key))return memo.get(key);
 const opts=[];
 for(const [k,b] of means){const y=S&b,u=wt(y),v=c-u;if(u&&v&&Math.max(u,v)<=(1<<(d-1)))opts.push([Math.max(u,v),k,y,u,v]);}
 opts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 for(const [_,k,y,u,v] of opts)if(solve(y,d-1,u)&&solve(S^y,d-1,v)){memo.set(key,true);plan.set(key,k);return true;}
 memo.set(key,false);return false;
}
if(solve(full,9,400)||!solve(full,10,400))throw Error("adaptive bound");
const leaves={};for(let i=0;i<400;i++){
 let S=full,d=10;while(wt(S)>1){const k=plan.get(S+"/"+d);if(k===undefined)throw Error("tree");const bit=means.find(x=>x[0]===k)[1];S=(bit>>BigInt(i)&1n)?S&bit:S&(full^bit);d--;}
 if(S!==(1n<<BigInt(i)))throw Error("leaf");leaves[10-d]=(leaves[10-d]??0)+1;
}
const fixed=[0,2,4,6,19,20,23,24,25,36,37,38,41,42].reduce((m,x)=>m|1n<<BigInt(x),0n);
if(new Set(W.map(x=>x&fixed)).size!==400)throw Error("fixed witness");

const D=new Set(), mask=means.reduce((a,[k])=>a|1n<<BigInt(k),0n);
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)D.add((W[i]^W[j])&mask);
const bins=Array.from({length:37},()=>[]);for(const x of D)bins[wt(x)].push(x);
const A=[];
for(const bin of bins){
 const selected=[];for(const x of bin)if(!A.some(y=>(x&y)===y))selected.push(x);
 A.push(...selected);
}
if(A.length!==6280||A.includes(0n))throw Error("constraints "+A.length);
let nodes=0;
function exists(A, allow, b){
 nodes++;if(!A.length)return true;if(!b)return false;
 let choice=0n,min=99, disjoint=0n, pack=0;
 for(const x of A){const y=x&allow;if(!y)return false;
  const w=wt(y);if(w<min){choice=y;min=w;}
  if(!(y&disjoint)){disjoint|=y;if(++pack>b)return false;}
 }
 for(let x=choice;x; x&=x-1n){const y=x&-x;allow^=y;if(exists(A.filter(z=>!(z&y)),allow,b-1))return true;}
 return false;
}
if(exists(A,mask,13))throw Error("13 exists");
console.log({clauses:A.length,nodes,leaves,first:plan.get(full+'/10')});
```
