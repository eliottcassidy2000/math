# Six adaptive reports still suffice with no reread

In the 343-state, 81-query Sudoku stack model of [Euler’s one-lie result](https://github.com/eliottcassidy2000/math/blob/992ffbc68141996d584ddbb02c9cba800805c092/research/sudoku-full-stack-sharp-wrong-reply-and-erasure-budgets.md), the adaptive optimum is still **six** when a named query may not be repeated on any branch. The lower bound is inherited because allowing repeats could only help. The upper bound below forbids a query by its column and all three gauge names; it does not impose a ban on returning to a column with a different gauge. Eight fixed reports remain attainable without repeats by the earlier eight distinct constant-gauge reads.

Use the same least six-bit representative for each of the 20 labels. Start with query 0. Relative to the increasing order of replies, the second queries are

    1,9,1,3,1,1,3,1,9,1,1,9,1,3,1,1,3,1,9,1.

The original policy had 0 in several of these entries. The carry here is an 81-bit *physical used-query mask*, not the set of labels seen. On each reply, (A) consists of candidates with no mismatch, (B) of candidates with one mismatch. A leaf stops only when their union is a singleton. With one read left and a surviving (A) plus any other candidate, the adversary can imitate the latter by spending the last lie. With two remaining and two unspent candidates, their differing answers can be split between the two candidates as one mismatch each. With two remaining and a unique unspent candidate colliding with a spent candidate on the immediate reply, that pair cannot be subsequently separated. The usual volume bound counts (1+19r) distinct transcripts per unspent candidate (and one per spent candidate); padded no-op replies after a solved leaf suffice for this bound, without counting a new physical query. These are sound pruning rules. Check every one of the 20 possible next replies. The verifier below visits 2,301,049 nonterminal uncached states on the recorded query order.

~~~js
const V=[[0,0,0],[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const S=[];
for(const a of V)for(const b of V)for(const c of V)
  S.push(a.map((v,i)=>v+4*b[i]+16*c[i]));
const R=m=>((m&1)<<1)|((m&2)>>1)|((m&4)<<1)|((m&8)>>1)|(m&48);
const q=m=>Math.min(m,m^63,R(m),R(m)^63);
const maps=[];
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++)
  maps.push(Array.from({length:64},(_,m)=>q([a,b,c].reduce((z,k,i)=>{
    const v=(m>>(2*i))&3;
    return z|((v===k?3:v===3?k:v)<<(2*i));
  },0))));
const Q=Array.from({length:81},(_,j)=>S.map(s=>maps[j%27][s[Math.floor(j/27)]]));


const U=S.map((_,i)=>i), labels=[...new Set(Q[0])].sort((a,b)=>a-b), memo=new Map();
let calls=0;
function solve(A,B,r,used){
 if(A.length+B.length<=1)return -1;
 if(!r||(A.length&&r===1)||(A.length>1&&r===2)||A.length*(1+19*r)+B.length>20**r)return -2;
 const key=r+"|"+A+"|"+B+"|"+used;
 if(memo.has(key))return memo.get(key);calls++;
 let answer=-2;
 for(let j=0;j<Q.length;j++){
   const bit=1n<<BigInt(j);
   if(used&bit)continue;
   const q=Q[j];
   if(!A.length&&r===1){if(new Set(B.map(i=>q[i])).size===B.length){answer=j;break;}continue;}
   if(r===2&&A.length===1&&B.some(i=>q[i]===q[A[0]]))continue;
   if(labels.every(x=>solve(A.filter(i=>q[i]===x),B.filter(i=>q[i]===x).concat(A.filter(i=>q[i]!==x)).sort((a,b)=>a-b),r-1,used|bit)!==-2)){answer=j;break;}
 }
 memo.set(key,answer);return answer;
}
const branch=x=>[U.filter(i=>Q[0][i]===x),U.filter(i=>Q[0][i]!==x)];
const policy=labels.map(x=>solve(...branch(x),5,1n));
if(policy.join()!=='1,9,1,3,1,1,3,1,9,1,1,9,1,3,1,1,3,1,9,1') throw Error('distinct-query policy');
console.log({policy,calls});

~~~

This is about reconstruction of the complete stack shadow under one adversarial wrong orbit label, not full Sudoku solving. Flagged erasures are a different model: if repeats are allowed, (z) erasures add exactly (z) adaptive reports on top of any established wrong-reply optimum, by retrying the flagged read for the upper bound and erasing the first (z) uninformative reads for the lower bound. The no-reread result here does not invoke that retry rule.
