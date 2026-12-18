# Feedback reduces the one-error order test from six reads to five

Keep the fixed 13-return multiset and exact guards 307 and 359. The target and 270 rivals are as in the [fixed-read error budget](https://github.com/eliottcassidy2000/math/blob/28947c7fc58bc91d84eeae41eb4a295aebab7e07/research/gilbreath-hub-thirteen-noisy-digit-order-test.md). With at most one wrong report, no rereads, and only target-versus-rival identification, **five adaptive physical digits are necessary and sufficient**. Four adaptive reads cannot suffice; six are needed if the bank is fixed in advance. A winning policy can start at digit 11 (one-based), and obtains its remaining queries from the recurrence below.

A state keeps the queried positions, the target's discrepancy count e, and the two sets R and S of rival words with exactly zero and one discrepancies. Sets use 270-bit masks. For a query at position j reporting symbol a, let M be the set of rivals having that symbol. The exact update is
```
R′ = R & M
S′ = (S & M) | (R & ~M)
e′ = e + [target[j] ≠ a].
```
One may stop exactly when the target is impossible or every rival is impossible. Otherwise a query wins if *every* possible output has a winning continuation. The recurrence tests every unused informative position. A position constant across the original fiber cannot help: restrict its output to its truthful value, which every feasible underlying word and error state can supply; then remove that query. There are 40 informative positions among the 65. This is an exhaustive finite decision recurrence, not a heuristic tree search or a reconstruction of all rival orders.

## Exact replay

Use `rivals` and `w` from the [clean order fiber](https://github.com/eliottcassidy2000/math/blob/fc38a55d74b298f8e3f8b72ec0047053f43c5d1c/research/gilbreath-hub-thirteen-six-minimal-banks-and-one-word-read.md). The one-step shortcut uses R′∪S′=R∪(S∩M) and tests all symbols directly. With the indicated query order, the five-step root is 11.

```js
const dig=n=>[36,12,6,3,1].map((d,i)=>Math.floor(n/d)%[3,3,2,2,3][i]);
const T=w.flatMap(dig),C=rivals.map(a=>a.flatMap(dig)),N=C.length,b=(1n<<BigInt(N))-1n;
const masks=T.map((t,j)=>Array.from({length:[3,3,2,2,3][j%5]},(_,k)=>C.reduce((a,v,i)=>a|(v[j]===k?1n<<BigInt(i):0n),0n)));
const candidates=masks.map((_,i)=>i).filter(i=>masks[i][T[i]]!==b);
function search(depth){let calls=0;const memo=new Map;
function f(n,read,e,R,S){calls++;if(e>1||!(R|S))return true;if(!n)return false;const k=[n,read,e,R,S].join(':');if(memo.has(k))return memo.get(k);if(n===1){for(const j of candidates)if(!(read>>BigInt(j)&1n)){if(masks[j].every((m,a)=>e+(a!==T[j])>1||!((R|(S&m)))))return true;}return false;}
for(const j of candidates)if(!(read>>BigInt(j)&1n)){const next=read|(1n<<BigInt(j));if(masks[j].every((m,a)=>f(n-1,next,e+(a!==T[j]),R&m,(S&m)|(R&~m)))){memo.set(k,j+1);return true;}}memo.set(k,false);return false;}
let yes=f(depth,0n,0,b,0n);return {yes,calls,root:memo.get([depth,0,0,b,0].join(':'))};}
const four=search(4),five=search(5);
if(candidates.length!==40 || four.yes || !five.yes || five.root!==11)throw Error("adaptive frontier");
```

Feedback saves one physical read on this marked wheel fiber. The result does not certify actual prime runs.
