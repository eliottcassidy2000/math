# Persistent orange survives the 105 and 1155 wheels

The [mod-15 cooling result](https://github.com/eliottcassidy2000/math/blob/4235fce0fc9b7543952484673f448467e187fb23/research/ramanujan-gilbreath-two-wheel-sharp-four-five-persistent-wall.md) distinguishes cooling from [legality locality](https://github.com/eliottcassidy2000/math/blob/287819396b233b5335ad1e49fd3ccbace5fc6633/research/gilbreath-mod105-mod1155-sharp-wheel-locality.md). Here are infinite admissible tapes on two larger wheels whose rows have an orange cell at **every** positive depth, and whose left edge is orange at infinitely many depths.

| Wheel | Positive half-gap cap | Spatial period | Normalized binary period | Orange certified at the left edge per binary period |
|---|---:|---:|---:|---:|
| 105 | 7 | 21 | 63 | at least 28 |
| 1155 | 9 | 165 | 1,048,575 | at least 524,750 |

“Orange” means at least two. These are counterexamples to universal cooling of the specified wheel languages, not to Gilbreath on actual primes. The caps are sharp for **admissibility of an infinite constant-parity tape**, not necessarily for failure of cooling with mixed-parity gaps.

## Why the period cannot cool

Both witnesses are all odd. The first absolute-difference row is all even, and later rows remain even. Reduce each divided-by-two row modulo 2. Its exact evolution is the one-sided Rule 90 update D=1+shift. If b_i=(gap_i−1)/2 mod 2, then the first normalized row is Db. Both words have odd spatial period and nonconstant b, so Db is nonzero. On the even-sum subspace for an odd spatial period, D is injective: its only full-space kernel vectors are the constants, and the nonzero constant has odd sum. D preserves the even-sum subspace and is therefore a permutation there. Thus the normalized row never becomes zero. Every nonzero bit certifies a value 2 mod 4 in the actual fold.

Starting at residue 1, each word visits only units and its sum is the entire modulus, so every repetition uses the same phase at every prime. For the 105 word, rotate the start forward by one gap to put the displayed bit on the left boundary; at 1155 the stated start already works. The periods and bit counts below are explicit integer replays, not probabilistic estimates.

## Why the caps are sharp for the constant-parity mechanism

On the wheel's unit residues, build arcs only for allowable half-gaps of the chosen parity. At cap 6 for wheel 105, the two graphs are acyclic and their longest paths have 19 and 29 arcs (even then odd). At cap 8 for wheel 1155 the corresponding numbers are 42 and 124. A legal infinite constant-parity tape would have to revisit a vertex, so the previous caps cannot support such a tape. Lower caps only remove arcs. This does not exclude a different mechanism with mixed parity.

```js
const words=["375157357357357537575","393795975979957599195795975999399753795975997395799395975997599759973579993395795799575997395795795993997575795795979597395795795975997599735799935997395795795975999"];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function check(M,H,w,k,wantPeriod,wantCount){
 const a=[...w].map(Number),n=a.length;let s=1;
 for(const x of a){if(x>H||x%2!==1)throw Error('gap');s+=x;if(gcd(s,M)!==1)throw Error('phase');}
 if(s!==M+1||n%2!==1)throw Error('cycle');
 const bits=a.reduce((z,t,i)=>z|(BigInt((t-1)/2%2)<<BigInt(i)),0n);
 const step=z=>z^((z>>1n)|((z&1n)<<BigInt(n-1)));
 const x=step(bits);if(!x)throw Error('zero');
 let z=x,t=0,K=0;
 do{K+=Number((z>>BigInt(k))&1n);z=step(z);t++;}while(z!==x&&t<=wantPeriod);
 if(t!==wantPeriod||K!==wantCount)throw Error('orbit');
}
check(105,7,words[0],1,63,28);
check(1155,9,words[1],0,1048575,524750);
function path(M,H,parity){
 const U=Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1),S=new Set(U),seen=new Map;
 function dfs(x){
   if(seen.has(x))return seen.get(x);
   seen.set(x,Infinity);let z=0;
   for(let h=1;h<=H;h++)if(h%2===parity&&S.has((x+h)%M))
     z=Math.max(z,1+dfs((x+h)%M));
   seen.set(x,z);return z;
 }
 return Math.max(...U.map(dfs));
}
if([path(105,6,0),path(105,6,1),path(1155,8,0),path(1155,8,1)].join()!=='19,29,42,124')throw Error('path');
```

The [two-tap Rule 90 clocks](https://github.com/eliottcassidy2000/math/commit/bf5cabb9b4853651fb61558be0bfc61fa31a4f56) provide a useful comparison: here the coprime wheel retains a single phase on the original half-gap word, whereas the odd cyclic period prevents loss of the normalized binary signal on the folded word. Neither register alone proves the claim.
