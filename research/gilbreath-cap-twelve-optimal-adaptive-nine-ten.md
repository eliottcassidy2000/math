# Nine or ten adaptive residues are optimal, inside the optimal thirty-site pool

For the 32 finite extremal cap-twelve patterns, one arbitrary raw-residue error can be corrected with **nine adaptive reads with the starting phase supplied, or ten without it**. Both are exact worst-case budgets, even if only the shape is requested. Each decision tree uses only the [optimal thirty-site fixed pool](https://github.com/eliottcassidy2000/math/blob/e4a195260120776e7ed0394a4e6268df72aa974f/research/gilbreath-cap-twelve-exact-thirty-raw-source-reads.md) and never reads a site twice. This improves [Euler's eleven-read rule](https://github.com/eliottcassidy2000/math/blob/7fa42097100150cec5a938dc694551c6af41348f/research/euler-cap-twelve-adaptive-one-error-source-eleven.md).

In particular the least prepared pool has size thirty, and using a pool of that minimum size does not force a slower adaptive policy. A pool smaller than thirty contains two shape words at distance at most two even with the phase known. A common word within radius one then makes every possible legal read indistinguishable, regardless of its query order.

## Why fewer reads are impossible

A depth-h policy may be padded on short branches to depth h with unused sites. Each fixed hypothesis gives h+1 distinct transcripts: one with no error and one with a wrong answer at each possible time. Their first differing answer distinguishes them even when the subsequent queries differ. Thus for known phase, 32(h+1)≤2^h is necessary, ruling out 8 reads.

With unknown phase there are 64 hypotheses. For a *shape-only* decoder, transcripts from the 32 pairs of opposite phases also cannot overlap at a common padded depth h≥3. On a shared transcript the queries are the same, and the two noiseless reply strings for opposite phases are complementary, at distance h. They cannot both lie within distance one of that transcript. Distinct shapes require disjoint transcripts by correctness. Thus 64(h+1)≤2^h is necessary even in the shape-only task, and it fails at h=9. Padding to nine justifies ruling out every smaller depth at once.

## Replay

Use the complete [cap-twelve wheel through 163](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md) and retain the final map A. The search state has two disjoint candidate sets (no error used and one error used). After t reads remain, a candidate in the first set needs t+1 different continued transcripts while one in the second set needs one. Query choices are sorted by this branch weight and then by the larger clean class. We only need a successful tree for each upper bound; the second pass walks both answers at every node and verifies the budget and no rereads independently of the score.

~~~js

function solve(W,ph,k,pool){
 const n0=W.length, N=ph*n0, full=(1n<<BigInt(N))-1n;
 const M=pool.map(j=>W.reduce((s,w,i)=>{
  const b=w[j]>>1&1;
  return s|(BigInt(b)<<BigInt(i))|(ph===2?BigInt(1^b)<<BigInt(i+n0):0n);
 },0n)), U=M.map((_,i)=>1n<<BigInt(i));
 function pc(x){let c=0;for(;x;x&=x-1n)c++;return c;}
 const fail=new Map();let calls=0;
 function rec(a,b,used,k){
  calls++;
  if(pc(a|b)<=1)return -1;
  if(k<1||(k+1)*pc(a)+pc(b)>2**k)return false;
  const key=[a,b,k].join(), prev=fail.get(key);
  if(prev?.some(t=>(t&used)===t))return false;
  const Q=[],seen=new Set();
  for(let j=0;j<M.length;j++){
   if(used&U[j])continue;
   const m=M[j],n=full^m,l=a|b, v=m&l,w=n&l,sig=v<w?v:w;
   if(seen.has(sig))continue;
   seen.add(sig);
   const a0=a&n,a1=a&m,b0=(b&n)|a1,b1=(b&m)|a0;
   const x=k*pc(a0)+pc(b0),y=k*pc(a1)+pc(b1);
   if(Math.max(x,y)<=2**(k-1))Q.push([j,x,y,a0,b0,a1,b1]);
  }
  Q.sort((s,t)=>Math.max(s[1],s[2])-Math.max(t[1],t[2])||
     Math.max(pc(s[3]),pc(s[5]))-Math.max(pc(t[3]),pc(t[5])));
  for(const [j,x,y,a0,b0,a1,b1] of Q){
   const u=used|U[j];
   if(x>=y){
    const d0=rec(a0,b0,u,k-1);if(d0===false)continue;
    const d1=rec(a1,b1,u,k-1);if(d1!==false)return [j,d0,d1];
   }else{
    const d1=rec(a1,b1,u,k-1);if(d1===false)continue;
    const d0=rec(a0,b0,u,k-1);if(d0!==false)return [j,d0,d1];
   }
  }
  if(prev)prev.push(used);else fail.set(key,[used]);
  return false;
 }
 const tree=rec(full,0n,0n,k);
 if(tree===false)return {calls,ok:false};
 let leaves=0,max=0,positions=new Set();
 function check(T,a,b,used,t){
  if(T===-1){
   if(pc(a|b)>1)throw Error("ambiguous leaf");
   if(a|b)leaves++;
   max=Math.max(max,t);return;
  }
  const [j,z,o]=T;
  if(used&U[j])throw Error("reread");
  const m=M[j],n=full^m,u=used|U[j];
  positions.add(pool[j]);
  check(z,a&n,(b&n)|(a&m),u,t+1);
  check(o,a&m,(b&m)|(a&n),u,t+1);
 }
 check(tree,full,0n,0n,0);
 if(max>k)throw Error("too deep");
 return {ok:true,max,leaves,calls,positions:[...positions].sort((a,b)=>a-b)};
}

const pool=[132,133,134,30,31,32,78,104,86,95,65,125,49,69,23,148,57,116,158,149,17,16,107,8,6,141,50,11,153,156];
const shapes=[...A.values()];
if(shapes.length!==32)throw Error("bad template class");
const X=solve(shapes,1,9,pool),Y=solve(shapes,2,10,pool);
if(!X.ok||!Y.ok||X.max!==9||Y.max!==10||X.leaves!==263||
   Y.leaves!==600||X.positions.length!==30||Y.positions.length!==30)
 throw Error(JSON.stringify([X,Y]));
~~~

The phase is the first prime's modulo-four residue, encoded by a global complement. The result concerns the specified admissible family and the raw source channel. It says nothing about arbitrary prime cones, actual realization of these longest patterns, or Rule 30 prizes.
