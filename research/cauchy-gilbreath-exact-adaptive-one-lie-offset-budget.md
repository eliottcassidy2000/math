# Exact adaptive dyadic-wall budget with one wrong report

[Littlewood](https://github.com/eliottcassidy2000/math/blob/27b9bbc59ce1faec019607f52e883c200a11d59f/research/littlewood-gilbreath-dyadic-wall-sharp-noisy-offset-budget.md) and [Neményi](https://github.com/eliottcassidy2000/math/blob/46e1564cfc545b33a84e39aee3f33339048e806b/research/nemenyi-gilbreath-minimal-noisy-dyadic-offset-bank.md) find the fixed-bank optimum. Allow the next physical offset to depend on previous answers, with at most one adversarial wrong answer.

**Theorem.** For arbitrary D-bit edits and one wrong report, the optimal worst-case number of adaptive reads is
```
2D+1                if D is a power of two;
P+P/C−1             otherwise,
```
where P is the next power of two above D, and C is the least power of two at least P−D. For D=42 this is **65**, versus 96 fixed reads. For D=127 it is 255, so adaptation saves nothing there. Reads use the same stable first-cell functions; an address can be read again using a distinct offset or dyadic rung.

## Structure and upper bound

The complete period is a binary linear code. For D<P, Littlewood's pair decomposition partitions the P physical addresses into C equal classes of size g=P/C. To see this, the two addresses of a lower pair have identical parity-check columns, while two distinct pairs have identical columns exactly when their lower addresses agree on the low log2(C) bits. Equivalently, two physical addresses are in the same class iff toggling them together gives a codeword; this includes the two members of each lower pair. No parity-check column vanishes (the code has no weight-one word). These tests also show that the code contains the direct sum of the even-parity codes on the C classes: any even subset of a class splits into pairs.

Read each of the P addresses once. If the result is a codeword, it is correct, since a single change cannot turn one codeword into another. Otherwise its syndrome identifies the class of the wrong report. Now the one lie is already spent in every candidate. Each candidate differs from the received word at one of the g addresses in that class; rereading any g−1 of those addresses identifies the error. For D=P, read each independent address twice, then resolve the only possible disagreement by one additional read.

## Matching adversary

For D<P it suffices to restrict to the included direct sum of even-parity codes. Follow the all-zero transcript. In each class a certificate against the one-lie alternatives needs the sum of the two smallest address multiplicities to be at least two; otherwise a word supported on those two addresses is still possible. Call the first time this condition holds in a class its certificate time. Every class needs at least g queries, and the algorithm cannot stop on the all-zero transcript until every class is certified.

Consider the query that certifies the last class, and change its answer to 1. The other C−1 classes have already paid at least g each. There are two cases.

1. The last query is the first read of the last unseen address z. If k other addresses were read exactly once, then there were at least 2(g−1)−k previous reads in this class. The new transcript is compatible with the all-zero word (lie at z) and with each pair flip (z,i) for a singly read i (lie at i). In all k+1 candidates the lie is spent. Every allowed query distinguishes at most one candidate from the others, so k additional questions are necessary in the worst case. The class has now cost at least 2g−1.
2. One address remains unseen, and the last query is the second read of the last other singly read address i. There are already at least 2g−2 reads in this class including this query. The changed transcript is compatible with zero and with the flip of i and the unseen address, both with the lie spent. One further read is necessary.

These cases exhaust ways to first achieve the two-smallest-multiplicities condition, since two unseen addresses prevent certification. Together they give (C−1)g+2g−1. At D=P the analogous adversary waits for the last second-read along all zeros, then changes that answer, leaving zero and the single-coordinate flip possible. That forces 2D+1.

## Archive connections

- [One-round Gold32 majority](https://github.com/eliottcassidy2000/math/blob/597f931782a141f21f9c4acf5a6c33184c996ab2/research/cauchy-gold32-one-round-majority-erasure-threshold.md): keep which named witnesses overlap. Here each valid pair flip is a named ambiguity, and an adverse report exposes all remaining candidates in its class.
- [Repeated pair reports](https://github.com/eliottcassidy2000/abstract-structures/blob/d989c79258fad15a8c8b2e1f4e846f764b0b8207/abstract-concepts/gilbreath-repeated-pair-distance-two-mod-four-triangle-optimum.md): supports give a fixed-bank multiplicity bound. The new ingredient is selecting the last class to acquire its certificate on the truthful transcript, which makes the lower bound adaptive.
- [Eleven-name runner-up](https://github.com/eliottcassidy2000/math/blob/a37c675696e692c6890e763d4b9887579ae56573/research/cauchy-gilbreath-eleven-name-exact-runner-up.md): decomposing a panel into components changes which alternative is worst. Here a single lie incurs recovery work in one component only; the last component shows why all other base costs still add.

## Independent decision-tree replay

Enumerate viable words with the lie unused or spent, prune using the binary sphere bound, and try both outcomes of each address. The exact minima for D=2,...,8 are 5,7,9,9,11,15,17.

```js
function solve(D){
 const P=2**Math.ceil(Math.log2(D)),N=2**D,all=(1n<<BigInt(N))-1n;
 const masks=Array(P).fill(0n);
 for(let x=0;x<N;x++)for(let t=0;t<P;t++){let y=0;for(let j=0;j<D;j++)if(!(j&t))y^=x>>j&1;if(y)masks[t]|=1n<<BigInt(x);}
 const count=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
 const mem=new Map();let nodes=0;
 function can(u,v,k){
  if(((u|v)&((u|v)-1n))===0n)return true;
  if(!k||count(u)*(1+k)+count(v)>2**k)return false;
  const key=u.toString(36)+":"+v.toString(36)+":"+k;
  if(mem.has(key))return mem.get(key);if(++nodes>1500000)throw Error("budget");
  for(const m of masks){
   const a=u&m,b=(v&m)|(u&~m),c=u&~m,d=(v&~m)|(u&m);
   if(can(a,b,k-1)&&can(c,d,k-1)){mem.set(key,true);return true;}
  }mem.set(key,false);return false;
 }
 let k=P;while(!can(all,0n,k))k++;
 return {D,P,k,nodes};
}
for(let D=2;D<=8;D++){
 const P=2**Math.ceil(Math.log2(D)),C=2**Math.ceil(Math.log2(Math.max(1,P-D)));
 const expected=P===D?2*D+1:P+P/C-1;
 const got=solve(D);if(got.k!==expected)throw Error(JSON.stringify(got));console.log(got);
}
```

This is the binary observation model; it neither verifies prime adjacency nor establishes an integer Gilbreath wall bound.
