# The cap-337 Gilbreath wheel misses exactly one 4-face

On the joint 30-offset union of hulls 756 and 776, [cap 347 realizes all late divisibility masks](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/research/gilbreath-756-776-sharp-347-universal-mask-cap.md). At the preceding prime, 337, the missing set is exactly **16** masks. They form a four-dimensional face: all 26 offsets outside **F={2,14,726,750}** must be hits, and the four bits in F are unrestricted. Equivalently, cap 337 realizes a mask exactly when at least one address outside F is *not* a hit. The early residue through 199 remains fixed as before.

For the proof, let S be the requested hit set and let ν(S) be the maximum number of disjoint two-site classes in S with distinct prime owners. For the inventories through 331, 337, or 347, realizability is equivalent to |S| ≤ m + ν(S), where m is the number of late primes. For necessity assign each hit to a prime witnessing it, obtaining at least |S|−m disjoint doubletons. For sufficiency use max(0,|S|−m) matching doubletons and assign every leftover hit a singleton via the same Hall argument as in the cap-347 note. At most seven doubletons are needed in these inventories; at least 14 primes remain, no prime excludes more than four singleton addresses, and no address loses more than ten available primes. In particular, realizability is downward closed here: deleting one site reduces ν by at most one. That property is a consequence of the Hall step, not merely of a prime test.

For cap 337, the replay gives ν(U−D)=7−|D| for all D⊆F. Such masks need 30−|D| hits, one above the 22+ν capacity. For each t outside F, ν(U−{t})=7, so the single deletion is feasible and all further deletions stay feasible. This proves the exact face without enumerating 2^30 masks. The six missing masks of weight 28 are precisely the six edges of a tetrahedron on F, where an edge is the pair of deleted addresses. The full missing layer profile is 1,4,6,4,1 in codimensions 0–4; that simplex incidence is literal in the late-mask model. Cap 331 is already the exact universal cap on each original 28-offset hull individually, but not on the common union.

```js
const U=[0,2,6,14,30,152,156,164,180,212,216,224,240,246,266,510,512,516,524,540,572,576,584,600,722,726,734,750,756,776],F=[2,14,726,750],P=Array.from({length:148},(_,i)=>200+i).filter(n=>{
 for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;});
const bit=t=>1<<U.indexOf(t);
const E=P.map(p=>[...new Set(U.map(x=>x%p))].map(r=>U.filter(x=>x%p===r)).filter(S=>S.length===2).map(([x,y])=>bit(x)|bit(y)));
function nu(D,m){
 let ans=0;function go(j,used,k){ans=Math.max(ans,k);for(let i=j;i<m;i++)for(const a of E[i])if(!((used|D)&a))go(i+1,used|a,k+1);}go(0,0,0);return ans;
}
if(P.length!==23||P[20]!==331||P[21]!==337)throw Error('inventory');
for(let j=0;j<16;j++){const D=F.filter((_,i)=>j>>i&1);
 if(nu(D.reduce((a,t)=>a|bit(t),0),22)!==7-D.length)throw Error('face');}
for(const t of U.filter(x=>!F.includes(x)))if(nu(bit(t),22)!==7)throw Error('outside face');
for(const D of [[266,776],[246,756]]){
 const mask=D.reduce((a,t)=>a|bit(t),0);
 if(nu(mask,20)!==7||nu(mask,21)!==7)throw Error('one-hull cutoff');
}
```
