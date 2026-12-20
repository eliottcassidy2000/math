# Transfer all child phases at once in the odd cap-nine wheel

[Euler's wheel through 59](https://github.com/eliottcassidy2000/math/blob/3013661a95c5a5eafe4568f95d94628133c33f28/research/euler-gilbreath-odd-cap-nine-wheel-through-59.md) scans a separate deleted wheel for each new forbidden residue. There is a bitset transfer with **no separate child scan** for testing which residues reach a threshold. It is most useful when the parent is near the incumbent, even if its visible single witness does not survive.

Let H(i) be the longest path in the parent wheel ending at an allowed vertex i. For a new prime p, let M(i,s) be the p-bit mask of deletion phases in which a path of length at least H(i)−s survives at i. Initialize it to all phases except the phase deleting i when H(i)≤s. Otherwise use the recurrence
```
δ(i,j) = H(i) − H(j) − 1        for each predecessor j→i
M(i,s) = keep(i) AND OR_{δ(i,j)≤s} M(j,s−δ(i,j)).
```
The δ is always nonnegative. Shortening the target relative to the parent height, rather than changing the boundaries, transports exactly the slack needed by another route. For a target B, OR M(i,H(i)−B) over ends with H(i)≥B. No slack above max(H)−B is needed.

**Proof.** Surviving target paths of positive length end with a surviving predecessor of length at least H(i)−s−1, which is the threshold H(j)−(s−δ(i,j)). Its phase must also keep i. Conversely every predecessor reported by the recurrence joins to i in the same phase. The zero-length case needs only the last bit. This gives exact induction along the index order. For zero slack this reduces to the union of all parent longest paths, not the set of vertices visited by one traceback.

For either of the two through-59 maximizing parent phases, **no mod-61 child attains even 267 gaps**, and exactly one child attains 266 (forbidden half-index residues 41 and 28, respectively). The same single child remains the only one reaching 265, 264 or 263 for each of these parents. This does **not** rule out a different parent supplying a better through-61 child. The replay below independently checks these local transfer masks against all ordinary child scans.

The mask implements the [named comparison and cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) principle: every coordinate is a genuinely different forbidden residue, and paths may share an observed height without supporting the same future choices. It is also a discrete Bellman recurrence on nonnegative edge slack.

```js
const out=(()=>{

const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}

function good(R,target){
 const p=Q[R.length],W=(1n<<BigInt(p))-1n,{max}=scan(R),d=max-target;
 if(d<0)return [];
 const H=Array.from({length:d+1},()=>Array(M).fill(0n));let Z=0n;
 for(const i of X){
  if(D[i]<0)continue;
  const ok=W^(1n<<BigInt(mods[R.length][i]));
  for(let s=0;s<=d;s++){
   if(D[i]<=s){H[s][i]=ok;continue;}
   let z=0n;for(const g of G){if(i<g||D[i-g]<0)continue;const e=D[i]-D[i-g]-1;if(e<=s)z|=H[s-e][i-g];}
   H[s][i]=z&ok;
  }
  if(D[i]>=target)Z|=H[D[i]-target][i];
 }
 return Array.from({length:p},(_,j)=>j).filter(j=>(Z>>BigInt(j)&1n)!==0n);
}
const seeds=[[8,8,6,9,16,16,29,30,27,17,57],[12,15,12,12,25,13,20,20,41,51,30]];
return seeds.map(R=>Array.from({length:6},(_,i)=>268-i).map(k=>{const a=good(R,k);
 const b=Array.from({length:61},(_,j)=>j).filter(j=>scan([...R,j]).max>=k);if(a.join()!==b.join())throw Error("mismatch");
 return [k,a];}));
})();
if(JSON.stringify(out)!=="[[[268,[]],[267,[]],[266,[41]],[265,[41]],[264,[41]],[263,[41]]],[[268,[]],[267,[]],[266,[28]],[265,[28]],[264,[28]],[263,[28]]]]")throw Error("slack transfer");
console.log(out);
```
