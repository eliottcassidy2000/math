# Rule 30 pivot 41: the exact chronological adaptive budgets are 17 and 18

Use the fixed-seed right-edge pivot in [Euclid's phase-decoder atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/bc09112fa952806007abb24aeb51af073e964cca), of period L=2^17 with complement at H=L/2. The reports are ordinary physical arc bits with chosen time offsets, as in [Shannon's sparse fixed bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) and [Euler's adaptive decoder](https://github.com/eliottcassidy2000/math/blob/7146394128951238f4b3684d0a56bbf4672221aa/research/rule30-pivot41-adaptive-28-read-phase-decoder.md). These are phase observations of the specified right-edge word, not the center trace or a proof about primes.

**The exact worst-case cost, even with strictly increasing queried offsets, is 17 without faults and 18 with one flagged erasure and no reread.** The largest queried offset from the initial time is 1956 without erasure and 2250 with erasure. The decision trees are represented by a deterministic rule, not a huge lookup table. For one erasure I also get a smaller fixed bank of 36 reads by pruning the published bank of 39; the fixed optimum remains open.

## Chronological decision rule and exact lower bound

Make the first read at offset 0. For each t in [0,H), put
```
g_t(d) = w(t+d) XOR w(t)
```
with indices read cyclically modulo L. Each phase t or t+H gives exactly the same g-vector by the complement. Keep one representative in [0,H) for each current possibility. The first read supplies the orientation bit once its representative is known. A later raw arc, XORed with the first bit, is a direct read of g_t(d); it does not cost another physical query.

For a current fiber U of even size, query the **first offset strictly larger than the previous queried offset** at which exactly half of U has g_t(d)=1. The exact replay below closes every such split, both without failures and when the adversary erases any one read. If the balanced query was erased, keep U intact and find the next balanced offset, strictly larger than the erased offset. If the very first read was erased, start the no-fault procedure at offset 1, then subtract one from the recovered phase. There is no repeated offset even on an erased branch.

Every successful split halves U; the honest tree has all 65,535 internal nodes, each with two nonempty children. Thus sixteen successful normalized reads and one orientation read suffice. The value 17 is optimal because a binary tree of depth below 17 has fewer than 2^17 leaves. With an erasure the adversary can force the first report to be erased; fewer than 18 total reads would again leave fewer than 17 binary reports. These lower bounds apply to arbitrary adaptive strategies, not just chronological ones.

The replay tests 65,535 can-still-erase nodes and 983,041 already-erased nodes. The largest honest queried offset at each normalized level is
```
174,348,1083,1358,1397,1624,1778,1805,1885,1896,1911,1920,1935,1944,1949,1956.
```
With offsets unrestricted the same first-balanced rule instead has maximum 1062, but chronology is retained in the main claim.

The separation from fixed reads is strict: [Shannon's autocorrelation obstruction](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) rules out 17 fixed reads. In fact any decoder with **four or more initial fixed offsets** still cannot attain worst-case 17. At the information bound, every branch after an initial fixed prefix must have exactly the capacity of its remaining subtree. Hence the prefix would give all equal-sized fibers, forcing all pairwise correlations to vanish. No four distinct offsets have that property in the exact zero-correlation graph.

## Replay the 17/18 decision trees

```js
const L=1<<17,H=L/2,W=new Uint8Array(L),cap=(1n<<42n)-1n;
let x=1n;for(let t=0;t<L;t++){
 W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&cap;
}
if(x!==1n||!W.every((v,i)=>v!==W[(i+H)&(L-1)]))throw Error("period");
const bit=(t,d)=>W[(t+d)&(L-1)]^W[t];
const nodes=[0,0],last=[0,0];
function check(U,prev,canErase){
 if(U.length===1)return;
 const h=U.length/2;
 for(let d=prev+1;d<H;d++){
   let z=0;
   for(let i=0;i<U.length;i++){z+=bit(U[i],d);if(z>h||z+U.length-i-1<h)break;}
   if(z!==h)continue;
   const A=[],B=[];for(const t of U)(bit(t,d)?B:A).push(t);
   if(A.length!==h||B.length!==h)continue;
   nodes[+canErase]++;last[+canErase]=Math.max(last[+canErase],d);
   check(A,d,canErase);check(B,d,canErase);
   if(canErase)check(U,d,false);
   return;
 }
 throw Error("no exact chronological split at "+prev+" for "+U.length+" phases");
}
check(Array.from({length:H},(_,i)=>i),0,true);
if(String(nodes)!=="983041,65535"||String(last)!=="2250,1956")throw Error([nodes,last].join("|"));
```

## Fixed one-erasure bank with 36 reads

Remove offsets 50379, 39473, 44258 from Shannon's 39-read bank. The following is the resulting list:
```
0,48453,17403,42585,14969,56410,112827,19209,111829,38155,283,13077,
118237,583,117344,35504,31126,6298,59389,114523,76734,80721,108232,
34053,22281,64970,106855,4102,116743,110037,77776,65437,75250,105056,
68398,28914
```
Its minimum Hamming distance is at least two. For a short verification, append the following to the previous simulator or run after defining L,W as above. Any two words at distance at most one agree on at least one of the two disjoint halves; the replay tests only such pairs and compares the whole record. This is an upper bound of 36, not a claim of fixed optimality.

```js
const S=[0,48453,17403,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,108232,34053,22281,64970,106855,4102,116743,110037,77776,65437,75250,105056,68398,28914];
const A=[],B=[];for(let t=0;t<L;t++){let a=0,b=0;for(let j=0;j<18;j++){a=(a<<1)|W[(t+S[j])&(L-1)];b=(b<<1)|W[(t+S[18+j])&(L-1)];}A.push(a);B.push(b);}
for(const [K,V] of [[A,B],[B,A]]){
 const H=new Int32Array(1<<18).fill(-1),next=new Int32Array(L);
 for(let t=0;t<L;t++){let i=H[K[t]];next[t]=i;H[K[t]]=t;for(;i>=0;i=next[i]){
   const z=V[t]^V[i];if((z&(z-1))===0)throw Error("distance below two");
 }}
}
```

## Archive draws

- [Adaptive Gilbreath prefixes](https://github.com/eliottcassidy2000/math/commit/2740869ed302e3f80dadca6478485fa51a6f2b51) distinguish querying a named prefix from an unrestricted arbitrary bank. Chronology is a separate constraint here, and every conditional cut is checked with it in force.
- [Nearest-prime Poisson edge](https://github.com/eliottcassidy2000/math/commit/224e4a2593603a4bbe4b87430878c357a76021bf) isolates a first selected event rather than a whole ambient profile. The decoder uses first-hit balanced splitters; their existence here is exact, not a Poisson assumption.
- [Split quadratic precision over a DVR](https://github.com/eliottcassidy2000/math/commit/41963b23264fea0af75942cff89fde1cc8463377) distinguishes arithmetic read costs from unconditional coefficient size. The present distinction between fixed and adaptive arc banks similarly depends on the allowed physical read, not merely on the clock size.
