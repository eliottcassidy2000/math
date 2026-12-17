# Exact fan-in versus depth for coordinate-first fresh XOR classification

**Proved.** This extends the [sensitive-checksum construction](https://github.com/eliottcassidy2000/math/blob/d33efd0ea0c10d229185b91352a80c41cf6b9a53/research/gilbreath-full-adaptive-classification-no-reread-sensitive-checksum.md) from the two-extra-check problem to every fan-in. Let f be a nonconstant Boolean predicate on n≥3 named flags. Read each coordinate once first. Afterward use adaptive XORs of at most k flags (2≤k≤n), never reading the same physical XOR twice. Allow at most one wrong answer overall and no erasures. With

    s = max_y |{i : f(y+e_i) != f(y)}|,

the exact worst-case total is **n + floor(s/k) + 2**. With rereads permitted the total instead is **n + ceil(s/k) + 1**. These formulas are for coordinate-first strategies, not arbitrary interleaved XORs.

## Lower bound from the last available fresh check

Fix a reported coordinate word y attaining s and follow the transcript on which every extra answer agrees with y. For each sensitive direction i, a true word y+e_i could have spent its lie on its coordinate read. Thus some later query on this transcript must touch i. At query j, write t_j for the number of sensitive directions touched for the first time. Follow the alternate answer at that query. This is consistent with y spending its lie there and with each of those t_j different words y+e_i reporting honestly. In the remaining subtree, on the path of honest answers from y, every one of those t_j directions must be touched again; otherwise its opposite classification is indistinguishable.

If there are T extra reads available in the worst case, the last query on the full time axis cannot first touch a sensitive direction; the penultimate can first touch at most k−1. Indeed k first hits require the penultimate mask itself to be exactly those k flags, and the single remaining query would have to repeat that mask. Earlier queries first touch at most k each. Consequently s≤(T−1)k−1, which gives T≥floor(s/k)+2. Allowing rereads changes the inequality to s≤(T−1)k.

## Matching strategy

For the reported word y, divide its sensitive directions into full blocks of size k and one remainder of size less than k. Query each block in order; singleton remainder blocks are padded with another flag. An agreeing answer rules out that block's sensitive corrections. At the first disagreement, the lie is spent: the true word is y or differs from y in one coordinate of the current query. Every remaining answer is honest.

* For a full block of size at least three, two proper submasks of size at least two cover the block. Test each (overlap is allowed). A nonzero normalized answer means a sensitive correction. For a two-flag block, use two pairs, each made from one block flag and the same outside flag; the outside bit cannot be the correction on this branch. All queries are fresh because completed block tests are disjoint from the current block.
* For a remainder of size at least two, add any outside flag to its mask and use one fresh query. For a singleton remainder, use a different padding flag from the first one. This is possible when n≥3. Only the sensitive singleton is common to the two queries; the newly added flag cannot be the correction.
* A zero sensitivity word needs no extra read. If every block agrees, return f(y).

This is at most floor(s/k)+2 extra reads, including when the last block is full. With rereads permitted, simply repeat the discrepant block once, using a bare singleton if needed. At k=1, the no-reread model has no checks left after the direct reads and cannot classify a nonconstant predicate.

## Gilbreath's 20-toll menu

At [prime 6,553,909](https://github.com/eliottcassidy2000/math/blob/f5c43f677dad56b3c28cdeb5c8085379a2f31cf7/research/gilbreath-five-bit-cartesian-bank-split-envelope.md), the named full-classification predicate consists of 17 fixed required flags and disjoint OR groups of sizes 2,3,2. Hence n=24 and s=20: at a passing word the compulsory flags are all sensitive, plus one for each OR group containing exactly one set bit. A failing word can have at most three correcting flips. The exact no-reread systematic adaptive totals are:

| Fan-in k | 2 | 3 | 4 | 5 | 7 | 10 | 20 | ≥21 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Total | 36 | 32 | 31 | 30 | 28 | 28 | 27 | 26 |

Thus the 26-read optimum takes fan-in at least 21 **if every coordinate is read first**. The count of passing patterns is (2²−1)(2³−1)(2²−1)=63, so Hardy's odd-count argument gives 26 as a lower bound even without the coordinate-first restriction when fan-in is unrestricted. This is a readout result on the finite named menu, not a new prime endpoint.

## Exact replay

Node.js checks all three-flag predicates and a deterministic 24-flag sample, including every indicated possible position of the wrong reply (and no lie).

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;}; 
function trial(n,k,f,x,lie){
 let y=0,reads=0,used=new Set();
 function ask(q){
  if(!q||pop(q)>k||used.has(q))throw Error('illegal query '+[n,k,q]); used.add(q);
  return (pop(q&x)&1)^+(reads++===lie);
 }
 for(let i=0;i<n;i++)y|=ask(1<<i)<<i;
 const p=f(y),S=[];for(let i=0;i<n;i++)if(f(y^(1<<i))!==p)S.push(i);
 let cap=n+(S.length?Math.floor(S.length/k)+2:0), o=p;
 const mask=(L)=>L.reduce((a,i)=>a|(1<<i),0);
 const off=(q)=>Array.from({length:n},(_,i)=>i).filter(i=>!(q>>i&1));
 const mismatch=q=>ask(q)!==(pop(q&y)&1);
 for(let i=0;i<S.length;i+=k){
  const A=S.slice(i,i+k), a=mask(A), outside=off(a);
  let q=a;if(A.length===1)q|=1<<outside[0];
  if(!mismatch(q))continue;
  if(A.length<k){
   const t=a | (1<<(A.length===1?outside[1]:outside[0]));
   o=p^+mismatch(t);
  }else{
   const u=k===2? (1<<A[0]) | (1<<outside[0]) : mask(A.slice(0,k-1));
   const v=k===2? (1<<A[1]) | (1<<outside[0]) : mask(A.slice(k-2));
   const h=mismatch(u); o=p^+(h||mismatch(v));
  }
  break;
 }
 if(o!==f(x)||reads>cap)throw Error('bad '+[n,k,x,lie,reads,cap]);
 return reads;
}
let tests=0;
for(let n=3;n<=3;n++)for(let f=0;f<(1<<(1<<n));f++)for(let k=2;k<=n;k++)for(let x=0;x<1<<n;x++)for(let j=-1;j<=n+4;j++){
 trial(n,k,w=>f>>w&1,x,j);tests++;
}
const f24=x=>+((x&131071)===131071 && (x&(3<<17))!==0 && (x&(7<<19))!==0 && (x&(3<<22))!==0);
let seed=5;
for(let i=0;i<600;i++){seed=(Math.imul(seed,1664525)+1013904223)>>>0;const x=(seed&16777215)|(i%3?131071:0);for(const k of [2,3,4,5,7,10,20,21,24])for(let j=-1;j<=37;j++){trial(24,k,f24,x,j);tests++;}}
if(tests!==247464)throw Error(tests); console.log(tests);
```
