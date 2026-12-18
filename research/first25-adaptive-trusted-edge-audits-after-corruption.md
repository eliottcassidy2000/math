# Adaptive audits of corrupted physical edge sensors

The [fixed trusted-bank experiment](./first25-trusted-physical-edge-sensors.md) chooses all trustworthy edge sensors before seeing any untrusted output. A different question is to read the untrusted sensors first, then audit selected edges against an independent, trustworthy read of the actual edge (not a reread of the corrupted sensor). On the ten spanning square-sum paths at order 25 the sharp worst-case numbers of such adaptive audits are **1, 3, 3, 4** for at most **1, 2, 3, 4** corrupted sensors respectively.

Delete all constant columns. A corruption there consumes budget and cannot enlarge the surviving candidate set, so the worst case occurs with all constant columns reported correctly. The table has 17 nonconstant columns. For each report keep the codewords within the Hamming budget. Solve the remaining exact decision tree by trying each coordinate that splits the candidate set, taking one plus the greater of the two recursive depths and minimizing over the available edges. An audit cannot be helpful twice, since once read its bit is constant on the remaining candidates. For budgets 1–4 there are 18,42,99,192 distinct nonempty candidate sets. The code below exhausts all reports and checks both these counts and the attained worst cases.

The underlying candidate table is the [noiseless eight-fixed/four-adaptive replay](./first-25-square-sum-paths-eight-fixed-four-adaptive-probes.md). This extension does not contradict the impossibility of correcting one bad physical bit by rereading it: the selected edge must be independently audited. Nor is it a Hamiltonian-path existence test; the hidden path is assumed to be one of the ten.

```js
const cols=[["1,24","0101010001"],["1,3","1011101110"],["1,8","1110111111"],["11,14","1000100000"],["12,13","1111111001"],["12,24","1010101110"],["13,23","1111111110"],["2,14","0111011111"],["2,7","0000100000"],["3,13","0000000011"],["3,22","1111111101"],["3,6","0000010000"],["4,12","0101010111"],["4,5","1000101000"],["5,11","0111010111"],["6,10","1111101111"],["7,9","1111011111"]], n=10, memo=new Map([[0,0]]);
const masks=cols.map(([,s])=>[...s].reduce((v,c,i)=>v|(Number(c)<<i),0));
function depth(S){
 if(!(S&(S-1)))return 0;
 if(memo.has(S))return memo.get(S);
 let m=99;for(const q of masks){let a=S&q;if(a&&a!==S)m=Math.min(m,1+Math.max(depth(a),depth(S^a)));}
 memo.set(S,m);return m;
}
const word=Array.from({length:n},(_,i)=>masks.reduce((m,v,j)=>m|((v>>i&1)<<j),0));
const w=Array.from({length:1<<cols.length},(_,i)=>i);
for(let i=1;i<w.length;i++)w[i]=w[i>>1]+(i&1);
const out=[];
for(let k=1;k<=4;k++){
 const sets=new Set();
 for(let r=0;r<w.length;r++){
  const S=word.reduce((s,v,i)=>w[v^r]<=k?s|1<<i:s,0);
  if(S)sets.add(S);
 }
 out.push([sets.size,Math.max(...[...sets].map(depth))]);
}
if(JSON.stringify(out)!=="[[18,1],[42,3],[99,3],[192,4]]")throw Error(JSON.stringify(out));
```
