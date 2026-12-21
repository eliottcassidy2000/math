# Width-64 Lucas lookup needs exactly twelve adaptive queries with one lie

One query chooses a literal nonzero width-s syndrome and tests whether it has charge one. A query can be repeated, and at most one answer may be silently wrong over the whole session. At width **64**, the exact worst-case cost is **12 adaptive queries**. For comparison the existing costs are [seven clean adaptive](./lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md), [120 clean fixed](./lagrange-gilbreath-lucas-laminar-fixed-membership-bank.md), and [299 fixed with one lie](./riemann-gilbreath-laminar-fixed-fault-budgets.md).

| Width | Distinct tables | Exact adaptive budget with at most one lie |
|---:|---:|---:|
| 4 | 5 | 6 |
| 8 | 12 | 8 |
| 16 | 27 | 9 |
| 32 | 58 | 10 |
| 64 | 121 | 12 |

With one additional *announced* erasure the exact width-64 cost becomes **13**: repeat the erased query; conversely the adversary can erase the first query, leaving the entire 12-query problem untouched. Without repeats no amount of literal querying can correct even one announced erasure at width 64. Rows 1 and 65 differ on exactly one literal syndrome, the width-64 word with ones only at the two endpoints; erasing that query makes them indistinguishable.

## Exact adversarial state search

Generate each table by the zero-padded Lucas row windows, and collapse duplicate tables and duplicate yes-sets. At width 64 this gives 121 hypotheses and 182 nonconstant questions. This matches the established representative range 0≤j<2P for P the next dyadic width. Track disjoint sets A (hypotheses needing zero lies so far) and B (needing one). For a yes-set S, the yes successor is
```
A' = A ∩ S,    B' = (B ∩ S) ∪ (A \ S);
```
for no replace S by its complement. Both answers must win. A singleton or empty surviving union is a leaf. Uniform queries are useless: the adversary can always give their predetermined truthful answer.

With r questions left, a necessary condition is (r+1)|A|+|B|≤2^r: for each surviving no-lie hypothesis, its truthful continuation and its r possible single-lie continuations have distinct response strings even for an adaptive tree. Hypotheses whose lie is spent use one each. Short leaves may be padded. The replay uses this necessary condition only for pruning, and otherwise tries every distinct restricted partition and both successors. Deduplicating a partition with its complement only exchanges the two children. Thus the failure at 11, as well as success at 12, is exhaustive. The solve visits 260 states including repeated/pruned calls at depth budget 11 and 1,203 at budget 12 with the displayed ordering. The first successful test at each state supplies an optimal strategy.

This controls adversarial errors in the local lookup, not errors in actual prime inputs or a new Gilbreath wall.

```js
function raw(s,j){let L=new Set;for(let k=0;k<j+s;k++){let w=0n;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===(k-i))w|=1n<<BigInt(i);if(w)L.add(w);}return L;}
function data(s){
const P=1<<Math.ceil(Math.log2(s)),ids=new Map();
for(let j=0;j<2*P;j++){const V=raw(s,j),key=[...V].sort().join();if(!ids.has(key))ids.set(key,[j,V]);}
const V=[...ids.values()],D=new Map();
for(let i=0;i<V.length;i++)for(const w of V[i][1])D.set(w,(D.get(w)||0n)|(1n<<BigInt(i)));
return{V,D};}
function game(width,t,limit=1000000){
 const {V,D}=data(width), U=(1n<<BigInt(V.length))-1n, Q=[...new Set(D.values())].filter(x=>x!==U);
 const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
 let visits=0;const M=new Map();
 function solve(A,B,r){
  if(++visits>limit)throw Error("limit");
  const n=pop(A),m=pop(B);
  if(n+m<=1)return true;
  if(r===0||(r+1)*n+m>2**r)return false;
  const idx=A+","+B+","+r;if(M.has(idx))return M.get(idx);
  const pool=[], seen=new Set, W=2**(r-1), active=A|B;
  for(const x of Q){
   const yes=x&active, no=active^yes, a=A&yes,b=B&yes, k=pop(a),l=pop(b);
   const left=r*k+l+n-k,right=r*(n-k)+m-l+k;
   if(left>W||right>W)continue;
   const id=yes<no?yes:no;if(seen.has(id))continue;seen.add(id);
   pool.push({yes,no,a,b,rank:Math.max(left,right),rev:left<right});
  }
  pool.sort((a,b)=>a.rank-b.rank);
  for(const {a,b,rev} of pool){
   const x=[a,b|(A^a),r-1],y=[A^a,(B^b)|a,r-1];
   if(rev?solve(...y)&&solve(...x):solve(...x)&&solve(...y)){M.set(idx,true);return true;}
  }
  M.set(idx,false);return false;
 }
 try{const answer=solve(U,0n,t);return {width,t,answer,visits,count:V.length,queries:Q.length};}catch(e){return{width,t,error:String(e),visits};}
}
const rows=[[4,6],[8,8],[16,9],[32,10],[64,12]];
for(const [s,k] of rows){
 const low=game(s,k-1),high=game(s,k);
 if(low.answer!==false||high.answer!==true)throw Error(JSON.stringify({low,high}));
 console.log({s,low:low.visits,high:high.visits});
}
```
