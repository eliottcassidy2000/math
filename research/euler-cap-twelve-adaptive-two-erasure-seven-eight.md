# Two raw residue erasures need exactly seven or eight adaptive reads

The [one-error adaptive count](https://github.com/eliottcassidy2000/math/blob/15574153fa48b82cc5e763354e52e25a074228f8/research/gilbreath-cap-twelve-optimal-adaptive-nine-ten.md) is nine with the starting phase known and ten with it unknown. For **two flagged erasures** rather than one wrong unflagged bit, the corresponding exact budgets are **seven and eight**, without rereading any physical site. The eight-read decoder stays inside the same optimal 30-site fixed pool. The seven-read decoder uses the full set of sites as its available pool; no claim of minimality for that pool is made.

For the lower bound, erase the first two queries. In the known-phase case at least five further bits are needed for 32 possibilities. In the unknown-phase case at least six are needed for 64 possibilities, **even if only the shape is requested**: two opposite phases of a fixed shape cannot share a transcript containing any unerased bit, since on that same query their values are complementary. Distinct shapes likewise cannot agree on a successful terminal transcript. Padding if necessary gives the bound for variable-depth trees.

For the upper bound, the state is the candidate set, already-used positions, remaining erasures and remaining queries. A query branches into the bit-one and bit-zero candidate subsets; the erasure branch keeps the full set while reducing its erasure budget. Prune if $h-d$ remaining informative answers give fewer than the current number of candidates, where $h$ is remaining depth and $d$ remaining erasures. The search returns a tree; the second pass verifies all legal reply branches independently. This establishes the upper bounds without requiring the search heuristics to be complete.

## Replay

Take the [complete admissible shapes through prime 163](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md), with A its final map of normalized offsets.

~~~js
function erase(W,ph,k,pool){
 const n=W.length,full=(1n<<BigInt(ph*n))-1n,M=pool.map(j=>W.reduce((s,w,i)=>{const b=w[j]>>1&1;return s|(BigInt(b)<<BigInt(i))|(ph===2?BigInt(1^b)<<BigInt(i+n):0n)},0n));
 const pc=x=>{let n=0;while(x){n++;x&=x-1n}return n};
 const memo=new Set();let calls=0;
 function f(a,u,d,h){
  calls++; let len=pc(a);
  if(len<=1)return -1;
  if(h<=d||len>2**(h-d))return false;
  let key=[a,u,d,h].join();if(memo.has(key))return false;
  const Q=[];
  for(let j=0;j<M.length;j++)if(!((u>>BigInt(j))&1n)){
   let b=a&M[j],c=a^b;
   if(b&&c&&Math.max(pc(b),pc(c))<=2**(h-d-1))Q.push([j,b,c,Math.max(pc(b),pc(c))]);
  }
  Q.sort((a,b)=>a[3]-b[3]);
  for(const [j,b,c] of Q){let U=u|(1n<<BigInt(j));
    let x=f(b,U,d,h-1); if(x===false)continue;
    let y=f(c,U,d,h-1); if(y===false)continue;
    let z=d?f(a,U,d-1,h-1):-1; if(z!==false)return [j,x,y,z];
  }
  memo.add(key);return false;
 }
 const tree=f(full,0n,2,k);if(tree===false)return {ok:false,calls};
 let depth=0,leaves=0;
 function check(T,a,u,d,t){if(T===-1){if(pc(a)>1)throw Error("ambiguous");depth=Math.max(depth,t);leaves++;return}
   const [j,x,y,z]=T;if((u>>BigInt(j))&1n)throw Error("repeat");const U=u|(1n<<BigInt(j)),b=a&M[j];check(x,b,U,d,t+1);check(y,a^b,U,d,t+1);if(d)check(z,a,U,d-1,t+1);
 }
 check(tree,full,0n,2,0);return {ok:true,depth,leaves,calls};
}
const W=[...A.values()];
const pool=[132,133,134,30,31,32,78,104,86,95,65,125,49,69,23,148,57,116,158,149,17,16,107,8,6,141,50,11,153,156];
const X=erase(W,1,7,Array.from({length:165},(_,i)=>i)),Y=erase(W,2,8,pool);
if(W.length!==32||X.depth!==7||Y.depth!==8||X.leaves!==672||Y.leaves!==1792)
 throw Error(JSON.stringify([X,Y]));
~~~

The decoder concerns only the 32 finite extremal templates and does not model arbitrary prime windows or prove Rule 30 results.
