# Exact average cost of naming an optimal elliptic tournament

[Parmenides's seven-read worst-case tree](https://github.com/eliottcassidy2000/abstract-structures/blob/14f9892b412dea40594d0e498ac175c1a1974507/concepts/exact-vs-noisy-traces/elliptic-tournament-interval-arc-query-budget.md) and [the signed sector isometry](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) give worst-case bounds. The exact uniform *expected* number of physical arc queries for either 60-word sector is **91/15**. A single tree optimizes both mean and worst case: 12 words use five reads, 32 use six, and 16 use seven.

An exact Bellman proof: for a surviving set S, the sum of all descendant leaf lengths measured from that state is minimum at F(S)=|S|+min_i(F(S∩B_i)+F(S∖B_i)), where B_i is the set of words with 1 at physical bit i, and minimize over splitting indices. F(S)=0 at a singleton. This holds by splitting the first query from both subtrees and has no depth cap. Minimize maximum depth second to certify simultaneous attainment. The replay gives leaf-length sum 364 over sixty words, and explores 1681 nontrivial states.

The independent factors in [the four-symmetry read ledger](https://github.com/eliottcassidy2000/math/blob/573a0df37fe2acdcacd3758e367f5ded1b7c468e/research/erdos-elliptic-level11-signed-interval-isometry-and-read-budgets.md) give exact means **196/15, 556/15, 737/15, 2252/15** for full translations, C31, C5, and none, respectively. Free bits each need one read. For any correct deterministic interleaved tree, condition on the full values of all other factors. The queries on the given factor then constitute a correct local decision tree, and its input is still uniform by independence. Average and add the component lower bounds. Concatenating individually optimal trees attains the sum; randomization cannot lower it. These noiseless averages and worst-case budgets are unchanged if the answer sought is the global-reversal class: a first physical query chooses exactly one labeled representative in each possible class, so a class decoder plus its first answer already identifies the labeled optimum. This applies to ordinary noiseless absolute-bit reads, not the fault model or a relative-XOR oracle.

```js
const W=Array.from({length:20},(_,s)=>[9,10,11].map(l=>
 Array.from({length:l},(_,i)=>1<<((s+i)%20)).reduce((a,b)=>a|b,0))).flat();
const B=Array.from({length:20},(_,i)=>W.reduce((m,w,j)=>
 m|((w>>i&1)?1n<<BigInt(j):0n),0n));
const cnt=m=>{let n=0;for(;m;m&=m-1n)n++;return n;};
const memo=new Map();
function f(s){
 if(!(s&(s-1n)))return [0,0,-1];
 if(memo.has(s))return memo.get(s);
 let best=[Infinity,Infinity,-1];
 for(let i=0;i<20;i++){
  const t=s&B[i]; if(!t||t===s)continue;
  const [a,h]=f(t),[b,k]=f(s^t);
  const z=[cnt(s)+a+b,1+Math.max(h,k),i];
  if(z[0]<best[0]||z[0]===best[0]&&z[1]<best[1])best=z;
 }
 memo.set(s,best);return best;
}
const all=(1n<<60n)-1n, hist={};
(function walk(s,h){
 if(!(s&(s-1n))){hist[h]=(hist[h]||0)+1;return;}
 const t=s&B[f(s)[2]];walk(t,h+1);walk(s^t,h+1);
})(all,0);
if(f(all).join()!=[364,7,0].join()||hist[5]!==12||hist[6]!==32||hist[7]!==16)throw Error("ledger");
```
This is a finite marked query result; no inference about rational rank.
