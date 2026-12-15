# Exactly n+1 adaptive seam flags recover a hidden cut

The [affine round-robin audit](https://github.com/eliottcassidy2000/math/blob/4cc2f76fee43d0134b8464a8f71bd132e3c2a277/research/tournament_affine_round_robin_autocorrelation_second_order_20261215.md) asks for a short read that still detects its worst balanced cuts. In the following **adaptive** observer no autocorrelation approximation is needed. A hidden labelled two-coloring is promised, up to swapping its two colors. A flag query on two disjoint duads ab|cd says whether both duads are monochromatic (equivalently, whether this seam distinguishes the cut from its converse). Allow any seam, not just pairs from the affine schedule. Exactly **n+1 flag reads** are necessary and sufficient in the worst case for n≥5. This does not give an n+1-query algorithm for arbitrary tournaments, or a fixed sparse affine bank that certifies every cut simultaneously.

## Lower bound: two negatives already cost the extra query

On the 2^(n−1) cut classes, every positive flag set is a codimension-two subspace, of relative size 1/4. Two such subspaces intersect in codimension at most four, so their intersection has relative size at least 1/16. Whatever the second query chosen after a first negative, the double-negative branch contains at least 1−1/4−1/4+1/16=9/16 of the cut classes. A tree of total depth n would then have only n−2 remaining binary replies, enough for at most half of the original classes. This proves n+1. Repeats do not help; the same calculation (stronger for repeated or overlapping predicates) applies.

## Upper bound: turn a positive into two trusted duads

Use the [five-cover on a named five-set](https://github.com/eliottcassidy2000/math/blob/82721c532e5098e912ed9d76cfc37c9dc71ceabe/research/tournament-mod4-fixed-integer-seam-budget-five.md). Stop once a flag is positive. If the first four are negative, the last is known positive without querying it. Thus at most four reads find trusted monochromatic ab and cd. Choose a reference vertex r outside these four. Query ab|rx for each x not in {a,b,d,r}; each response reads the color of x relative to r. The color of d is that of c. Finally query cd|ra, fixing both a and b relative to r. This uses n−4+1=n−3 further reads. All seam duads in these probes are pairwise disjoint within a query, as required.

After recovering the cut on V=F₂^m (when n is a power of two), a Walsh transform of the recovered signs takes O(n log n) arithmetic and gives the exact affine-bank autocorrelation energy, hence the exact coverage in the affine audit. The data acquisition was only n+1 flags for that particular hidden cut. A read that is forced positive under the cut promise is not necessarily a useful exact read on an unrestricted binary tournament.

Replay verifies the optimum on five through eight labels by explicit flag decision trees and independently counts the five-label worst-optimal mean (71/16 under uniform cut classes). Archive guides: the [fixed repair rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/7c39afacc242b986dd6aebc11b9e9b7417a2acf1/abstract-concepts/tournament-mod-four-seams-optimal-exact-upgrades.md) gives the complete five-cover; the [noisy omission survival flags](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee6e4d13e2ae82de9cb8ab2db4941d1bd3817358/notes/project11-noisy-omission-survival-flag-classification.md) distinguish reconstructing a class from learning a linear direction; and the [seed parity boundary read](https://github.com/eliottcassidy2000/math/blob/d65be3c3f5384081b2dbf83ab892834104e5d175/research/gilbreath_pinned_three_block_pascal_exact_depth_width_transition.md) motivates retaining precisely the marks needed for a far-field calculation. No arithmetic gluing follows.

```js
console.log((()=>{
function solve(n){
 const S=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=a+1;c<n;c++)for(let d=c+1;d<n;d++)if(new Set([a,b,c,d]).size===4)S.push([a,b,c,d]);
 const N=1<<(n-1),U=(1n<<BigInt(N))-1n,bin=[];
 for(const [a,b,c,d] of S){let m=0n;for(let x=0;x<N;x++)if(((x>>a^x>>b)&1)===0&&((x>>c^x>>d)&1)===0)m|=1n<<BigInt(x);bin.push(m);}
 const pc=x=>{let j=0;while(x){x&=x-1n;j++;}return j;};
 const M=Array.from({length:n+2},()=>new Map());let nodes=0;
 function F(x,d){
  if((x&(x-1n))===0n)return true;
  if(!d||pc(x)>1<<d)return false;
  let a=M[d].get(x);if(a!==undefined)return a;nodes++;
  for(const p of bin){let y=x&p,z=x^y;if(y===0n||z===0n||pc(y)>1<<(d-1)||pc(z)>1<<(d-1))continue;if(F(z,d-1)&&F(y,d-1)){M[d].set(x,true);return true;}}
  M[d].set(x,false);return false;
 }
 let ans=[];for(let d=n;d<=n+1;d++)ans.push([d,F(U&bin[0],d-1)&&F(U^bin[0],d-1),nodes]);return {n,ans};
}
return [5,6,7,8].map(solve);
})());
const d=(()=>{
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);let S=[];for(let a of E)for(let b of E)if(E.indexOf(a)<E.indexOf(b)&&!a.some(v=>b.includes(v)))S.push([a,b]);
const flags=S.map(P=>Array.from({length:16},(_,u)=>P.every(([a,b])=>!((u>>a^u>>b)&1))?1<<u:0).reduce((a,b)=>a|b,0));
const memo=new Map();
function F(C){if((C&(C-1))===0)return [0,0,0];if(memo.has(C))return memo.get(C);let best=[Infinity,Infinity];
for(let i=0;i<flags.length;i++){let A=C&flags[i];if(!A||A===C)continue;let B=C^A,a=F(A),b=F(B),cost=Math.max(a[0],b[0])+1,s=C.toString(2).replace(/0/g,"").length+a[1]+b[1];if(cost<best[0]||cost===best[0]&&s<best[1])best=[cost,s,i];}
memo.set(C,best);return best;}
const best=F(65535),paths=[];function tree(C,p){if((C&(C-1))===0){paths.push([Math.log2(C),p]);return;}let j=F(C)[2];tree(C&flags[j],[...p,[S[j],1]]);tree(C&~flags[j],[...p,[S[j],0]]);}
tree(65535,[]);return {best, histogram:paths.reduce((a,p)=>(a[p[1].length]=(a[p[1].length]??0)+1,a),{}),nodes:memo.size,S,tree:paths};
})();console.log({best:d.best,histogram:d.histogram,nodes:d.nodes});
```
