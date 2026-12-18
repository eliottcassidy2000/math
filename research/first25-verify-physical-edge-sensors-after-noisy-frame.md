# One noisy frame first: post-read verification of the size-25 path

The [fixed trusted physical bank](./first25-trusted-physical-edge-sensors.md) must be chosen before seeing any sensor output and needs seven trusted edges for one bad sensor or eight for two. Change the timing: take the noisy frame of all 32 sensors free, and then cleanly verify named physical edges using a separate trusted measurement. A raw reread of the same corrupted sensor does not count. The new exact worst-case numbers of verifications are:

| wrong physical bits | adaptive after the frame | one bank chosen from the frame |
|---:|---:|---:|
|0|0|0|
|1|1|1|
|2|3|3|
|3|3|5|
|4|4|6|
|5|4|7|
|6 or more|4|8|

'One bank' is chosen after the noisy frame but cannot depend on the subsequent verified values. Both columns are worst case over reachable noisy frames, with direct physical-edge queries only. In particular the eight-sensor theorem is not contradicted, because the trusted edges need not be fixed before the frame arrives.

## Exact recurrence

The ten paths differ on seventeen active edge addresses. The fifteen constant coordinates can be removed: a flipped constant coordinate only consumes a portion of the error budget independent of the candidate, and the worst case can choose all constants correct. Thus enumerate the 2^17 active frames. Frame y defines the candidate set C={w: Hamming(y,w)≤t}. Nonempty C are exactly the possible sets. Trusting one edge e splits C by its truthful incidence. The exact adaptive depth obeys

    D(C)=1+min_e max(D(C with e=0),D(C with e=1))

over nontrivial splits, with D=0 for a singleton. Recursion over proper subsets never rereads any physical edge. The after-frame fixed depth is the minimum size hitting all pairwise disagreement supports within C, not just the nearby pairs of the original ten. Enumerating over C deduplicates received frames but never coalesces candidate paths.

At two bad bits, active frame 89750 in the replay has four candidates (zero-based path indices 3,4,5,6), and every useful physical edge splits them 1+3. Two questions therefore cannot suffice, even though four states fit in two abstract bits. At four bad bits, active frame 89747 has eight candidates. Only 1–24 and 12–24 give 4+4 splits, and on each such split at least one group of four has no balanced physical comparison. Hence three questions cannot suffice. At six bad bits a reachable frame has all ten candidates; after this point the upper and lower bounds have already met the unconstrained identification problem and cannot move further.

This is a named hardware choice, not receiver-side repetition and not a claim about Hamilton paths beyond n=25. The [after-error parity reserve](./gilbreath-tight-reserve-simple-query-majority-threshold.md) is a separate instance where changing the timing and availability of exact comparisons changes the optimum. The [first-25 adaptive XOR budgets](./heraclitus-first25-adaptive-physical-edge-touch-budgets.md) do not allow an initial noisy full read followed by a trusted repair. For a different contraction with near-ambiguous physical endpoints, see the [literal chord's stitch ports](./literal-radius-chord-two-slice-square-sum-stitch-floor.md).

## Replay

```js
const E=[],A=Array.from({length:26},()=>[]);
for(let a=1;a<=25;a++)for(let b=a+1;b<=25;b++)if(Number.isInteger(Math.sqrt(a+b))){
 const i=E.length;E.push([a,b]);A[a].push([b,i]);A[b].push([a,i]);
}
const W=[];
function dfs(x,V,F,d){if(d===25){W.push(F);return;}for(let [y,i] of A[x])if(!(V>>y&1))dfs(y,V|(1<<y),F|(1n<<BigInt(i)),d+1);}
dfs(18,1<<18,0n,1);
const active=E.map((_,i)=>i).filter(i=>new Set(W.map(w=>w>>BigInt(i)&1n)).size>1);
const f=W.map(w=>active.reduce((a,i,j)=>a|(Number(w>>BigInt(i)&1n)<<j),0)), P=[];
for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)P.push(f[a]^f[b]);
const pc=n=>{let k=0;for(;n;n&=n-1)k++;return k;};

let truth=Array.from({length:active.length},(_,j)=>f.reduce((S,w,i)=>S|(((w>>j)&1)<<i),0));
const memo=new Map();
function depth(S){if(pc(S)<2)return 0;if(memo.has(S))return memo.get(S);
 let best=99;for(const M of truth){let a=S&M,b=S^a;if(a&&b)best=Math.min(best,1+Math.max(depth(a),depth(b)));}
 memo.set(S,best);return best;}
function run(t){
 const byMask=new Map(), minNeeded=Array.from({length:5},()=>0);
 for(let y=0;y<1<<active.length;y++){
  let S=0;for(let i=0;i<f.length;i++)if(pc(y^f[i])<=t)S|=1<<i;
  if(!S)continue; if(!byMask.has(S))byMask.set(S,y);
  minNeeded[depth(S)]++;
 }
 const max=Math.max(...[...byMask.keys()].map(depth));const masks=[...byMask].filter(([S])=>depth(S)===max);
 return {t,max,maskCount:byMask.size,maxSize:Math.max(...[...byMask.keys()].map(pc)),hist:minNeeded,masks:masks.slice(0,4).map(([S,y])=>[S,y,pc(S)]) };
}

const Pairs=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++) Pairs.push([1<<i|1<<j,f[i]^f[j]]);
const pn=new Map();
function fixed(S){if(pn.has(S))return pn.get(S);
 const rest=Pairs.filter(([b])=>(b&S)===b).map(([,w])=>w);
 let ans=0;
 for(let c=0;c<=8;c++){
  let rec=(j,r,T)=>{if(!r)return rest.every(w=>w&T);
   for(let i=j;i<=active.length-r;i++)if(rec(i+1,r-1,T|1<<i))return true;
   return false;};
  if(rec(0,c,0)){ans=c;break;}
 }
 pn.set(S,ans);return ans;
}
function candidates(y,t){let S=0;for(let i=0;i<10;i++)if(pc(y^f[i])<=t)S|=1<<i;return S;}
function scores(t){
 const masks=new Set();for(let y=0;y<1<<active.length;y++){let S=candidates(y,t);if(S)masks.add(S);}
 return [Math.max(...[...masks].map(depth)),Math.max(...[...masks].map(fixed))];
}
if(active.length!==17||JSON.stringify(Array.from({length:7},(_,i)=>scores(i)))!=="[[0,0],[1,1],[3,3],[3,5],[4,6],[4,7],[4,8]]")
 throw Error("frontier");
if(candidates(89750,2)!==120||depth(120)!==3||candidates(89747,4)!==1018||depth(1018)!==4)
 throw Error("lower witnesses");
```
