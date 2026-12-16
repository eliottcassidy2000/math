# Twelve adaptive Latin carry reports are necessary with one wrong answer

This closes the [11–12 gap](https://github.com/eliottcassidy2000/math/blob/249863638ef5e39322f69fa3ed1f98e3704a5a56/research/moore57-six-bit-latin-adaptive-one-fault-eleven-to-twelve.md) for the named six-bit Latin chart. Carry questions are ANDs of specified literals from distinct two-bit groups; one reported answer may be wrong. The optimum is **exactly twelve** in this local query model. The upper bound is the linked twelve-query strategy. The lower bound is a complete finite state calculation, not a physical-grid error bound.

A state (A,B) records possible assignments if the error has not or has already occurred, respectively. These sets are disjoint. A query with true-one set X and true-zero set Y takes the states to
```
reported 1: (A intersect X, (B intersect X) union (A intersect Y))
reported 0: (A intersect Y, (B intersect Y) union (A intersect X)).
```
An adaptive tree with d questions left succeeds exactly if it can choose a query whose two successor states both succeed. The base case is |A union B|≤1, with an empty branch vacuous. The only prune in the replay is the necessary bound (d+1)|A|+|B|≤2^d: for each assignment in A the truthful path plus one path with its first wrong answer at each depth are all distinct, and no two assignments can finish with the same answer history. Queries may be repeated. Memoization stores exact two-set bit masks and the exact depth.

By permuting the three groups, exchanging their two coordinates and complementing individual input literals, all first questions are equivalent. After the first reported one an eleven-question budget can succeed; after the first reported zero it cannot. The exact recurrence visits 10,969 states with repetitions (3,310 distinct memoized nontrivial states). This rules out every eleven-question strategy, hence all shorter budgets as well.

This uses the same distinction as the [named noisy coverage decoder](https://github.com/eliottcassidy2000/math/blob/d97cf7c8e0b52082e6dfc7922938cd7ac6932031/research/moore57-support90-noisy-grid-and-margin-joint-decoder.md): a wrong **report** is modeled at the query layer and is not identified with a physical edge change.

```js
const U=(1n<<64n)-1n, Q=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 let m=0n;for(let x=0;x<64;x++)if((x>>i&1)===a&&(x>>j&1)===b)m|=1n<<BigInt(x);
 Q.push([m,U^m,i,j,a,b]);
}
const small=Array.from({length:65536},(_,i)=>i.toString(2).replace(/0/g,"").length);
const pc=x=>small[Number(x&65535n)]+small[Number(x>>16n&65535n)]+small[Number(x>>32n&65535n)]+small[Number(x>>48n&65535n)];
const cache=Array.from({length:13},()=>new Map);let calls=0;
function solve(A,B,d){
 calls++;const na=pc(A),nb=pc(B);
 if(na+nb<=1)return true;
 if(na*(d+1)+nb>(1<<d)||d===0)return false;
 const key=(A<<64n)|B,memo=cache[d];if(memo.has(key))return memo.get(key)>=0;
 const cand=[];
 for(let q=0;q<Q.length;q++){
  const [x,y]=Q[q],ay=A&x,an=A&y,by=(B&x)|an,bn=(B&y)|ay;
  
  const wy=pc(ay)*d+pc(by),wn=pc(an)*d+pc(bn);
  if(Math.max(wy,wn)>1<<(d-1))continue;
  cand.push([Math.max(wy,wn),q,ay,by,an,bn,wy>=wn]);
 }
 cand.sort((a,b)=>a[0]-b[0]);
 for(const [,q,ay,by,an,bn,yf]of cand){
  if(yf?solve(ay,by,d-1)&&solve(an,bn,d-1):solve(an,bn,d-1)&&solve(ay,by,d-1)){
   memo.set(key,q);return true;
  }
 }
 memo.set(key,-1);return false;
}
const [x,y]=Q[0];
const no=solve(y,x,10),yes=solve(x,y,10);
if(!yes||no||calls!==10969)throw Error('unexpected minimax result');
console.log({yes,no,calls,cache:cache.map(x=>x.size)});
```
