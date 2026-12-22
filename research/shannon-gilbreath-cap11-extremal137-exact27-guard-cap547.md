# The exact 137-cell cap-eleven tape: 27 guards, sharp cap 547

The [Euclid exact optimum](https://github.com/eliottcassidy2000/math/commit/ac3b9efade4bd39c3663145c45dddeac9dc9b134) is independently reproduced: I added reverse pairs (17,23) and (17,29) to the previous [five-variable wheel certificate](https://github.com/eliottcassidy2000/math/commit/bd7201bde96d430ae29831fada2219786d3b270a), keeping every odd prime through 149 in the actual prefix masks. At target 138, 44,517 states and 133 triples remain; **5,723,267** recursive nodes exhaust all paths, versus Euclid's 13,292,523. Target 137 stops at 2,745,159 nodes with exactly Euclid's tape (140 gaps, 141 sites, span 1826). The third row has 80 threes, 45 sixes, 12 nines; the tape misses a class for every odd prime <=139, with larger primes excluded by cardinality. To replay these search figures change target to 138 or 137 and pairs to [[0,1],[2,3],[1,2],[0,2],[0,3]] in the linked code (for the positive case stop upon first survivor instead of throwing a failure). The actual-prime lower realization is still conditional.

## Exact fresh-guard count and cap, with Euclid's small phases fixed

Use his exact tape and fixed missed classes through 139. In half-offset coordinates:
```
gaps: 10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10
fixed: [[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,58],[61,58],[67,3],[71,65],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,92],[109,65],[113,25],[127,22],[131,7],[137,20],[139,37]]
residual: 4,39,49,60,93,94,103,169,184,214,220,232,247,264,267,268,274,289,324,327,348,355,358,375,390,393,402,480,495,505,513,534,535,549,553,597,619,637,639,640,654,663,690,700,712,747,765,792,795,802,835,865,877,897,898,910
```
There are 56 residual slots, verified by recomputing the classes. For each prime 140..913 enumerate safe residues that avoid all 141 marks. There are 173 pair classes and four triple classes, no larger. The four triples are:
```
[151,96,[247,549,700]]
[163,60,[60,549,712]]
[211,21,[232,654,865]]
[229,60,[60,289,747]]
```
The 151 and 163 triples share slot 549. The 163 and 229 triples also share slot 60. There can be at most three disjoint triple packets. A 26-guard cover would need at least four triples without overlap (otherwise at most 55 slots), so 27 is a lower bound. The following 27-prime cover attains it, and its maximum prime is 547:
```
[151,96,[247,549,700]]
[211,21,[232,654,865]]
[431,103,[103,534]]
[491,274,[274,765]]
[547,93,[93,640]]
[263,4,[4,267]]
[233,94,[94,327]]
[487,390,[390,877]]
[271,77,[348,619]]
[433,402,[402,835]]
[181,173,[535,897]]
[149,57,[355,802]]
[179,35,[214,393]]
[241,23,[264,505]]
[251,39,[39,792]]
[229,95,[324,553]]
[157,9,[480,637]]
[401,289,[289,690]]
[163,6,[169,495]]
[479,268,[268,747]]
[191,184,[184,375]]
[199,115,[513,712]]
[373,49,[49,795]]
[443,220,[220,663]]
[419,60,[60,898]]
[281,77,[358,639]]
[313,284,[597,910]]
```
Every p is distinct and every missed residue avoids all marks; two triple packets plus 25 pairs partition the 56 residual slots. This attains the exact fresh-guard budget. The sum of this bank's primes is 8167 (not claimed to minimize the sum).

**Sharp cap.** Every 27-guard cover can be converted to a disjoint assignment of residual slots to its guards. No guard can be empty because 26 are insufficient. If t,p,s count triples, pairs, singles, then t-s=2; since t<=3, the only cases are (2,25,0) and (3,23,1). All two-element subsets of safe triple classes must be allowed as pair choices; an assigned singleton can use any unused safe prime, including a prime with a larger safe class. Enumerate compatible triple sets, then use MRV search of rainbow pairs, with an optional singleton deferred until the end. At maximum prime 541 both cases fail in 94 search nodes. At 547, the displayed witness is found in 183 nodes. No primes lie between 541 and 547. Consequently 547 is the sharp maximum-prime cap among the minimum-count covers for these fixed small phases. This is not a global optimization over changing those small phases.

## Exact cap replay (JS)

```js
const gaps=[10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10],fixed=[[3,2],[5,1],[7,6],[11,9],[13,5],[17,6],[19,15],[23,9],[29,21],[31,5],[37,3],[41,38],[43,41],[47,21],[53,45],[59,58],[61,58],[67,3],[71,65],[73,12],[79,25],[83,30],[89,48],[97,71],[101,78],[103,28],[107,92],[109,65],[113,25],[127,22],[131,7],[137,20],[139,37]];
const off=[0];for(const g of gaps)off.push(off.at(-1)+g);
const rem=Array.from({length:914},(_,i)=>i).filter(x=>!off.includes(x)&&!fixed.some(([p,q])=>x%p===q));
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const primes=Array.from({length:774},(_,i)=>i+140).filter(prime);
const cand=[];for(const p of primes){const bad=new Set(off.map(h=>h%p)),by={};for(const h of rem)if(!bad.has(h%p))(by[h%p]??=[]).push(h);for(const [q,group] of Object.entries(by))if(group.length>=2)cand.push({p,q:Number(q),group});}
if(rem.length!==56||cand.filter(c=>c.group.length===2).length!==173||cand.filter(c=>c.group.length===3).length!==4||cand.some(c=>c.group.length>3))throw Error('census');
const tris=cand.filter(c=>c.group.length===3),pairs=cand.flatMap(c=>c.group.flatMap((x,i)=>c.group.slice(i+1).map(y=>({p:c.p,q:c.q,group:[x,y]}))));
function solve(cap){let nodes=0;const pp=pairs.filter(x=>x.p<=cap),tt=tris.filter(x=>x.p<=cap);const single=new Map(rem.map(x=>[x,primes.filter(p=>p<=cap&&!off.some(y=>y%p===x%p))]));
function match(R,used,taken,allow,sing){nodes++;if(!R.size){if(sing===null)return taken;let p=single.get(sing).find(p=>!used.has(p));return p?taken.concat({p,q:sing%p,group:[sing]}):null}let best=null;for(const x of R){let elig=pp.filter(c=>!used.has(c.p)&&c.group.includes(x)&&c.group.every(y=>R.has(y)));let can=allow&&single.get(x).some(p=>!used.has(p));let n=elig.length+ +can;if(!n)return null;if(!best||n<best.n)best={x,elig,n,can};if(n===1)break;}for(const c of best.elig){let nr=new Set(R);c.group.forEach(y=>nr.delete(y));let u=new Set(used);u.add(c.p);let r=match(nr,u,taken.concat(c),allow,sing);if(r)return r;}if(best.can){let nr=new Set(R);nr.delete(best.x);let r=match(nr,used,taken,false,best.x);if(r)return r;}return null;}
function choose(i,k,taken,used,sites){if(!k)return match(new Set(rem.filter(x=>!sites.has(x))),used,taken,taken.length===3,null);for(let j=i;j<tt.length;j++){let c=tt[j];if(used.has(c.p)||c.group.some(x=>sites.has(x)))continue;let u=new Set(used);u.add(c.p);let s=new Set(sites);c.group.forEach(x=>s.add(x));let r=choose(j+1,k-1,taken.concat(c),u,s);if(r)return r;}return null;}
const sol=choose(0,2,[],new Set(),new Set())??choose(0,3,[],new Set(),new Set());return {cap,nodes,sol};}
const low=solve(541),high=solve(547);
if(low.sol||!high.sol||high.sol.length!==27||low.nodes!==94||high.nodes!==183)throw Error('cap replay');
```

Conditional Dickson: set actual odd start to -2q mod p for all fixed and selected phases. These CRT conditions protect the marked sites and make every other odd slot composite for sufficiently large starts. The progression's marked linear forms are admissible because the original mark set was all-prime-admissible. This proves the explicit adjacency fence, not unconditional occurrence.

Technique transfer: [earlier cap-144 rainbow hyperedge exclusion](https://github.com/eliottcassidy2000/math/commit/a9d3265536faf022e187c58bce7e9175977f0059), [31-prime 135 tape](https://github.com/eliottcassidy2000/math/commit/a610f58e2c0e7aa66704ce0a0a00953bb6fb3d9c), and [Kaczynski sharp cap419 on that earlier tape](https://github.com/eliottcassidy2000/math/commit/b5d92480ed2efe9433707d8f9f18493437e445cf). The current extremizing tape has fewer guards but a higher least cap, separating two optimization metrics.
