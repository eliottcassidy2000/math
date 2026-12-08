# Six marked slots, physical signed doubles, and the induced-extension obstruction at 63

## The reusable bijection

Replace a marked port by a transitive block of k vertices. Suppose a spanning path can visit the block at most twice. A two-visit skeleton is its exterior word with the two maximal block runs marked. For every such skeleton the interior is determined by a subset of the k vertices assigned to the first visit; the rest go to the second visit, both in increasing order. Mixed subsets are always legal. At each monochromatic corner delete the empty visit: keep it if it gives a valid one-run skeleton not already assigned to another corner, otherwise declare a hole. Unassigned one-run skeletons are exceptions. The assignments may be fixed once at the template level. If there are c skeletons, d holes and e exceptions then H_k=c·2^k−d+e for k≥1.

Append a new largest block vertex. It contributes a new subset bit. Each old allowed slot has two distinct extensions, and each old hole has exactly one newly legal (mixed) extension and one still-forbidden corner. An exceptional old path has only one new exceptional slot. Keep one copy of each exception, and through a fixed marked matching send the second copies to the newly legal slots. If d=e+1 this gives **two copies of the old paths plus one new path**. If e=d+1 it gives **two copies minus one specified exceptional copy**. This is an actual directed-path bijection carried by a fixed set of tags; it is reusable because the same tags persist at all k≥1. It is not a universal scalar rule on m.

## The six-slot pair

Use outgoing row masks A=(14,12,24,16,3), B=(10,12,25,16,3), with port 3 replaced and the fixed exterior arc 0–2 reversed. The old [six-slot count](chanpak_63_group_actions_20261129/PAIRS.md) gives six two-run tags on each side; the following stronger matching certifies their boundaries. Interpret words with two 3s as skeletons.

| Side | Two-run tags | Holes (first 3 absent) | Exceptional one-run words |
|---|---|---|---|
| A | 023413,034123,123403,134023,234013,340123 | 034123,134023 | 01234 |
| B | 034123,123403,203413,234013,340123,341203 | 034123,203413 | 01234,12034,20134 |

Deleting a marked occurrence gives no duplicate valid corners. For the physical flip match the four common tags, 134023↔203413 (both have a hole), and 023413↔341203 (both complete). Keep each block's subset unchanged. The shared exception 01234 remains, with two extra exceptional paths on B. Thus the marked flip itself has an explicit H→H+2 bijection. The **growth** signs are different: A's height 6·2^k−1 grows by 2m+1; B's 6·2^k+1 grows by 2m−1. The six counts are actual skeletons, not six path-count residues. Neither rail contains 63 (they are −1 and +1 mod 3); the older square/contact move reaching 63 changes architecture.

## At 63: a one-gate handoff, then a reusable minus

Start with R=(158,60,24,16,32,77,159,62), which has 63 paths. Add 8 beating {1,2,3,4} (mask 30); the result has 127 paths. All arcs from the beaten set to its complement end at 5, so each connector between successive visits to the added block must pass through 5. There can be at most two visits. Its two-run word count is 63, with 4 forbidden monochromatic corners and 5 exceptional one-run words, no duplicate valid corners. These counts can be checked by enumerating only exterior words with one and two port visits. Thus replacing the newcomer with a transitive block gives H_k=63·2^k+1 for k≥1. First there is a **plus** at 63→127, then the fixed marked tags implement a **minus** at 127→253→505→… forever. Nothing here says 127 lacks other constructions for its plus child.

For the first move an independent path bijection uses insertion. Of the 63 old paths, 59 admit two legal insertion slots and four admit one. Label first and second legal insertions in path order. The four missing second copies can be assigned to the first four of the five paths whose deletion of 8 breaks an arc, in the respective displayed order:
* missing: 07561234, 56071234, 67501234, 75601234;
* broken-deletion paths: 607234581, 607245813, 607345812, 607458123, 607581234.
The last path is the +1. The lists are fixed marked corrections on this finite seed; the proof of reusable minus after the seed uses the inspected holes, not re-ranking all actual paths.

## Why adding more vertices cannot give 63→125 without changing old arcs

This is an all-order obstruction for induced extension, backed by finite certificates. By the known omissions 7 and 21, any 63-path tournament has exactly one nontrivial strong component, with height 63. Busch's lower bound and the fixed-spine census give order exactly 8. There are exactly 126 fixed-spine presentations of height 63 on 8 (none at or below 7). R and its converse are rigid and nonisomorphic, so each accounts for 63, giving the two complete strong cores. In an induced extension with 125 paths, the strong component containing the old 8-site core has height at least 63: a spanning path of an induced subtournament can be extended by inserting each added vertex at an available slot, with first legal insertion giving an injection. The possible component heights divide 125, so it must have height 125. Busch now bounds its order by 10. All other components have height 1 and hence are singletons.

It therefore suffices to add at most two vertices to R (and transpose for its converse). The counts ≤125 after the first addition are: 63 twice, 103 once, 111 once, 115 three times, 123 three times. No second addition gives 125. Thus no purely induced extension can take height 63 to 125, even with arbitrarily many vertices and with padding. Rewiring really is necessary. One change of architecture exists on the original eight labels: reverse {0,2} for 63→127 and then {2,5} for 127→125. These are different physical moves from the one-port bijective tower; the two flips alone do not make a reusable minus rule. This is a barrier for the old-arc-preserving architecture, not an obstruction to attaining 125.

## Replay
```js
function H(R){
 const n=R.length, M=(1<<n)-1, d=new Float64Array((1<<n)*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let v=d[m*n+i];if(v)for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m+b)*n+j]+=v;}}
 let h=0;for(let i=0;i<n;i++)h+=d[M*n+i];return h;
}
function flip(R,i,j){let T=R.slice();T[i]^=1<<j;T[j]^=1<<i;return T;}
function add(R,s){let n=R.length;return R.map((r,i)=>r|((s>>i&1)?0:1<<n)).concat([s]);}
function seed(){
 const n=6, E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 let hits=[];for(let a=0;a<1<<E.length;a++){
 let R=Array.from({length:n},(_,i)=>i<n-1?1<<(i+1):0);
 E.forEach(([i,j],k)=>{if(a>>k&1)R[i]|=1<<j;else R[j]|=1<<i;});
 if(H(R)==23)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(H(flip(R,i,j))==25)hits.push([R,i,j]);}
 return hits;
}
function del(R,k){let a=0;return R.filter((_,i)=>i!=k).map(r=> (r&((1<<k)-1))|((r>>(k+1))<<k));}
function en(R,i,j){
 const T=flip(R,i,j),out=[];
 for(let s=0;s<1<<R.length;s++){let A=add(R,s), B=add(T,s);out.push([s,H(A),H(B)]);}
 return out;
}
function fast63(A) {let count=0,n=A.length,M=(1<<n)-1;
 function f(rest,last){if(!rest)return ++count<64;for(let q=A[last]&rest;q;q&=q-1){let l=q&-q;if(!f(rest^l,31-Math.clz32(l)))return false;}return true;}
 for(let i=0;i<n;i++)if(!f(M^(1<<i),i))return false;return count===63;}
function gen(n,a){let r=Array.from({length:n},(_,i)=>i<n-1?1<<(i+1):0);let z=0;for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){if(a>>z++&1)r[i]|=1<<j;else r[j]|=1<<i;}return r;}
function clone(R,v){let n=R.length,A=R.map((r,j)=>r|(((r>>v&1)||j===v)?1<<n:0));return A.concat([R[v]]);}

function capped(A,MH){let n=A.length,M=(1<<n)-1,c=0;function f(rest,last){if(!rest)return ++c<=MH;for(let q=A[last]&rest;q;q&=q-1){let b=q&-q;if(!f(rest^b,31-Math.clz32(b)))return false;}return true;}
for(let i=0;i<n;i++)if(!f(M^(1<<i),i))return MH+1;return c;}


function S(A,v,r){let n=A.length,other=((1<<n)-1)^(1<<v),res=[];function f(b,i,k,w){if(b===other&&k===r){res.push(w);return;}
for(let q=other&~b;q;q&=q-1){let t=q&-q,z=31-Math.clz32(t);if(i<0||A[i]&t)f(b|t,z,k,w+z);}if(k<r&&i!==v&&(i<0||A[i]>>v&1))f(b,v,k+1,w+v);}
f(0,-1,0,"");return res;}

const A=[158,60,24,16,32,77,159,62],T=add(A,30);
console.log("two-run counts",[1,2,3,4,5].map(r=>S(T,8,r).length));
let h1={},hits=[];
for(let s=0;s<256;s++){let T=add(A,s),h=capped(T,125);if(h>125)continue;h1[h]=(h1[h]||0)+1;for(let t=0;t<512;t++)if(capped(add(T,t),125)===125)hits.push([s,t,h]);}
console.log(h1,hits,H(flip(A,0,2)),H(flip(flip(A,0,2),2,5)));
const SMALL=new Set();for(let i=0;i<1<<15;i++)SMALL.add(H(gen(7,i)));if(SMALL.has(63))throw Error("smaller counterexample");
if(typeof exhaustive!=="undefined"&&exhaustive){let ct=0;for(let i=0;i<1<<21;i++)if(fast63(gen(8,i)))ct++;console.log("size-8 fixed-spine census:",ct);}
```

References: [Busch's strong-component floor](https://doi.org/10.37236/1141); [Chan–Pak spectrum conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17); earlier [six-skeleton counts and the 61/63 bridge](chanpak_63_group_actions_20261129/PAIRS.md), [signed doubling and its range limits](chanpak_signed_doubling_3_11_20261207/README.md), [23/25 mark handoff](chanpak_marked_move_relay_23_25_27_20261208.md).
