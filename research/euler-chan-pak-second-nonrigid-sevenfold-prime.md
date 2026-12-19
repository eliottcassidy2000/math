# The next nonrigid strong witness on the Chan–Pak sevenfold prime lane is 7 × 827

The [first nonrigid case](https://github.com/eliottcassidy2000/math/blob/b0db9abe66830e7cff6059035d1c99a42d4c19c7/research/euler-chan-pak-prime-frontier-first-order-seven-symmetry.md) is 7·593. The next prime p with a nonrigid strong tournament of count 7p is **827**. There is no larger marked quotient below this threshold. This concerns true C7 symmetry, not general representability of targets.

## The extension dichotomy

At these counts a nonrigid strong tournament has just one moved seven-orbit by the first threshold's reduction. Contract it to v in a strong quotient. If the quotient has at least five vertices, take an induced strong four-set S through v, as in the first threshold proof. If an outsider has arcs both to and from S, adding it gives a strong five-set through v. Otherwise every outsider is either dominated by S or dominates S. Both classes must occur, or strong connectivity fails; moreover some arc goes from a dominated vertex a to a dominating vertex b. Then S, a, b induce S→a→b→S, with all the indicated arcs, a strong six-set through v. Keeping the full moved orbit when lifting either set, extension by insertion can only increase the count.

An exhaustive subset check gives a minimum of **7·927** over all strong five-quotients and both cyclic modules. For the displayed six-quotient family the minimum is **7·13201**. These bounds exclude all bigger quotients at 7·827 or below. On four-quotients the only normalized counts are 593, 603, 827, 837, of which 593 and 827 are prime (trial division through 28 suffices for 827). The previous three-quotient cases give only 309 and 315. This proves the claimed second threshold; at 827 symmetry is exactly C7 by the order and divisibility argument.

## Replay

Use the functions H, expand, and strong from the linked first-threshold article. In the code below, `q` is an array of outgoing bitmasks; vertex zero always names the rotating module.
```js
function Q(n,z){
 const q=Array(n).fill(0);
 for(let i=0,t=0;i<n;i++)for(let j=i+1;j<n;j++,t++)
  if(z>>t&1)q[i]|=1<<j;else q[j]|=1<<i;
 return q;
}
const mods=[[1,2,3],[1,2,4]];
let min5=Infinity,min6=Infinity;const four=new Set;
for(let z=0;z<1024;z++){const q=Q(5,z);if(strong(q))for(const S of mods)min5=Math.min(min5,H(expand(q,7,S))/7);}
for(let z=0;z<64;z++){
 const q=Q(4,z);if(!strong(q))continue;
 for(const S of mods)four.add(H(expand(q,7,S))/7);
 const x=[...q,0,0];
 for(let i=0;i<4;i++){x[i]|=16;x[5]|=1<<i;} x[4]|=32;
 for(const S of mods)min6=Math.min(min6,H(expand(x,7,S))/7);
}
if(min5!==927||min6!==13201||[...four].sort((a,b)=>a-b).join()!=="593,603,827,837")throw Error("threshold");
```
