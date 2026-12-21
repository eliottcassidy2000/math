# K5 strong marked observer: ten adaptive reads are optimal; ten fixed reads impossible

This extends [Euler's six-read K4 observer](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) and [Littlewood's seven-fixed lower bound in its 193-probe bank](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md). The present bank is larger: allow **every** subset of **every** alternating cross path that visits the n−1 unomitted core vertices and the n−1 border vertices, for any omitted core vertex and every ordering of the two shores. All positive entries remain a degree-two forest. The [strongification preserving mod four](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md) applies to every query.

At K5 there are 1024 labeled cores, each with ten independent arc bits. The exact query budget:
* **Adaptive ten**, optimal by 1024 leaves. All leaves are at depth ten and no physical mask is reread along a route.
* **Fixed between eleven and fourteen**. No ten-probe fixed panel works, even allowing every sparse cross path and complementing readouts. The fourteen masks in the data file separate all 1024 cores. The sharp fixed optimum is not yet known.
* The reusable stored summary remains exactly ten bits.

The physical bank has 23,851 masks, 23,576 distinct nonconstant truth tables up to complement, and 2,200 balanced truth tables up to complement. For comparison K4 has 715 masks, 703 distinct nonconstant tables up to complement, and 260 balanced tables. In that larger K4 bank, the number of perfectly balanced fixed subsets of size 0,...,6 is
    1,260,13950,80632,17596,228,0.
This independently extends the earlier restricted-bank nonadaptive exclusion: even the full path-subset bank needs seven fixed reads at K4.

## Explicit ten-read tree, independent replay

The [literal decision tree data](https://github.com/eliottcassidy2000/math/blob/a71a4743256884a3653da0e95ce3be78039a0c9b/research/data/shannon-k5-strong-border-ten-read-tree.json) contains 1,023 nodes as [mask,invert] pairs in breadth-first order, plus the 1,024 core labels in transcript order. The fixed bank of fourteen is also included.

To use it: start at node 0, take the bit (H−1)/2 mod2 XOR invert. Advance to node 2i+1 for zero or 2i+2 for one. After ten queries the leaf index i−1023 gives the source arc mask in the data. Each strong host has eleven vertices (five core, four fixed transitive border, and two singleton cyclic wrapper vertices).

Generation uses exact binary truth vectors, choosing the first available balanced split in a fixed order of the path-subset bank. There were no dead subproblems nor backtracking: all 2,047 tree nodes succeeded on their first balanced split. I independently evaluated Hamilton counts modulo four by subset DP on the nine-vertex unwrapped host for **every one of the 10,240 queries** along all 1,024 source routes, and checked the predicted leaf and absence of physical repeats on every route. The two-vertex wrapper has the identical bit by the theorem. This is a finite checked result, not an all-n claim.

## Why a fixed ten-panel is impossible

Any fixed ten-panel distinguishing 1,024 cores must use every ten-bit transcript exactly once. Hence each subset of probes has fibers of the same cardinality, and in particular all probes are individually balanced. Such a subset can be enumerated by extending only when the next probe splits every current fiber in half.

To reduce the 2,200 balanced columns, relabel the five core vertices by S5, which preserves the path-subset bank and permutes the 1,024 source rows. Group candidate anchor masks by their sorted five four-bit rows (equivalently, minimize the mask under all row permutations). There are 37 anchor orbits represented in the normalized truth bank. If a perfectly balanced panel exists it can be relabelled to contain one of these anchors, complementing or substituting identical truth tables as required. For each anchor, enumerate all other balanced columns in increasing bank order, filtering by the equal-split rule. This exact exhaustive search visits 26,976 nonempty anchored subsets, with depth counts
    37,9608,17291,40,0,0,0,0,0,0
for subset sizes 1,...,10. The largest perfectly balanced fixed subset is already size four. For instance masks 524560,37760,14600,528385 achieve four. This proves the fixed-ten impossibility; it is not a lower bound of fourteen.

## Reproducible truth-vector construction

By [Grinberg–Stanley's Rédei–Berge expansion](https://arxiv.org/abs/2307.05569), (H−1)/2 mod2 is the parity of the number of directed odd cycles. The empty packing contributes one and a packing with at least two cycles contributes a multiple of four. We use this identity only to compute the whole truth table efficiently; the independent DP verifies the adaptive result without needing the cycle compiler.

The source arc assignment order is lexicographic (i,j), i<j, bit one for i→j. Cross bit is i(n−1)+j, one for core i to border j. The border is transitive in increasing j. Every Boolean truth vector is a nonnegative BigInt with one bit for each core mask. The following reproducible compiler enumerates all directed cycles with their minimum vertex as root, transforms cross negatives via Boolean 1+X, and evaluates the sparse mask bank.

```js
function compile(n){
 const m=n-1,N=2*n-1,C=1<<(n*(n-1)/2),full=(1n<<BigInt(C))-1n;
 let arc=Array.from({length:n},()=>Array(n).fill(0n)),b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let z=0n;for(let k=0;k<C;k++)if(k>>b&1)z|=1n<<BigInt(k);
  arc[i][j]=z;arc[j][i]=full^z;b++;
 }
 let poly=new Map();
 function ext(x,y,P,Q,V){if(x<n&&y<n)return [P,Q,V&arc[x][y]];
  if(x>=n&&y>=n)return [P,Q,x<y?V:0n];if(x<n)return [P|1<<(x*m+y-n),Q,V];return [P,Q|1<<(y*m+x-n),V]}
 function dfs(start,last,used,len,P,Q,V){
  if(len>=3&&(len&1)){let [p,q,v]=ext(last,start,P,Q,V);if(v)for(let z=q;;z=(z-1)&q){let k=p|z;poly.set(k,(poly.get(k)||0n)^v);if(!z)break}}
  for(let j=start+1;j<N;j++)if(!(used>>j&1)){let [p,q,v]=ext(last,j,P,Q,V);if(v)dfs(start,j,used|1<<j,len+1,p,q,v)}
 }
 for(let s=0;s<N;s++)dfs(s,s,1<<s,1,0,0,full);
 function perm(a){if(!a.length)return [[]];let r=[];for(let i=0;i<a.length;i++)for(let p of perm(a.slice(0,i).concat(a.slice(i+1))))r.push([a[i],...p]);return r}
 let banks=new Set([0]),BP=perm(Array.from({length:m},(_,i)=>i));
 for(let i=0;i<n;i++)for(let a of perm(Array.from({length:n},(_,j)=>j).filter(j=>j!==i)))for(let b of BP){
  let mask=0;for(let j=0;j<m;j++){mask|=1<<(a[j]*m+b[j]);if(j+1<m)mask|=1<<(a[j+1]*m+b[j]);}
  for(let z=mask;;z=(z-1)&mask){banks.add(z);if(!z)break}
 }
 let sig=new Map();for(let mask of banks){let y=0n;for(let z=mask;;z=(z-1)&mask){y^=poly.get(z)||0n;if(!z)break}
  if(y===0n||y===full)continue;let key=y>(full^y)?full^y:y;if(!sig.has(key))sig.set(key,{y:key,mask,invert:y!==key});
 }return {full,B:[...sig.values()],physical:banks.size,perm};
}
const pc=x=>x.toString(2).replaceAll("0","").length;
function tree(g,k,B){if(!k)return {leaf:g.toString(2).length-1};for(let v of B){let z=g&v.y;if(pc(z)!==(1<<(k-1)))continue;return {mask:v.mask,invert:v.invert,l:tree(g^z,k-1,B),r:tree(z,k-1,B)}}throw Error("no split")}
const {full,B,physical,perm}=compile(5);
if(physical!==23851||B.length!==23576)throw Error("bank");
const bal=B.filter(v=>pc(v.y)===512),P=perm([0,1,2,3,4]),anchors=new Map();
for(let v of bal){let rows=Array.from({length:5},(_,i)=>v.mask>>(4*i)&15);let key=Math.min(...P.map(p=>p.reduce((s,i,j)=>s|(rows[i]<<(4*j)),0)));if(!anchors.has(key))anchors.set(key,v)}
let counts=Array(11).fill(0);
function walk(g,cs,k){counts[k]++;if(k===10)return;for(let i=0;i<cs.length;i++){let v=cs[i],gg=g.flatMap(z=>[z&v.y,z&(full^v.y)]);walk(gg,cs.slice(i+1).filter(w=>gg.every(z=>pc(z&w.y)===(1<<(8-k)))),k+1)}}
for(let v of anchors.values())walk([v.y,full^v.y],bal.filter(w=>w.y!==v.y&&pc(w.y&v.y)===256),1);
if(counts.join()!=="0,37,9608,17291,40,0,0,0,0,0,0")throw Error("balanced census");
let T=tree(full,10,B);
```

The [one-eighth information theorem](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md) counts stored reusable information. The [old mod-four tournament ghost](https://github.com/eliottcassidy2000/math/blob/main/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md) explains the additional parity digit; the [five-node marked metagraph tilings](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_recursive_four_state_20261004.md) suggest treating the 1024 labelled masks as a ten-bit state, not just their isomorphism classes. The sharp discrepancy between adaptive, fixed and stored resources is the genuine communication lesson. There is still no reduction from a missing scalar Chan–Pak count to violating any of these budgets.
