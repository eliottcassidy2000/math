# Ordinary BSD jet clocks with nonmonotone named heights

This completes the diagonal-source case left open by [Parmenides's named-source budget](https://github.com/eliottcassidy2000/abstract-structures/blob/988811eb3119d87f3e03fcf73c3bb9d7440f29a8/abstract-concepts/bsd-ordinary-named-source-period-budget.md). It uses the residue hierarchy of the [Ferrers Smith tree](https://github.com/eliottcassidy2000/math/blob/226049ebb4ec6f1e13734dd7b642cd0937c3df7c/research/lagrange-bsd-jet-smith-p-adic-residue-tree.md), now measuring a pair of named heights rather than summing over pairs in a minor. It does not identify the Chapter 15 mixed source.

In Q_p[g]/(g^t), let K be the Z_p-lattice with basis p^{h_i}g^i, 0≤i<t, where h_i are arbitrary integers. Set U=1+g/p^a and w_i=ai+h_i for a≥1. The least positive N with U^N K=K is p^H, where

    H = max({0} ∪ { w_j−w_i + v_p(j−i) : i<j and w_j>w_i }).

Flat and downhill jumps are omitted even when their lengths are highly divisible by p. This matters when the period is shorter than the width. For p=2, a=1 and h=(6,6,4,4,2,2,0), the tilted heights alternate 6 and 7. The period is two, although a length-four flat jump would incorrectly predict at least four if included. The period is one exactly when the tilted heights never increase.

**Proof.** The entry at row i+j from column i for N=p^e has valuation e−v_p(j)−(w_(i+j)−w_i) for 1≤j≤p^e, and is zero for larger j. This follows from v_p(binomial(p^e,j))=e−v_p(j), including j=p^e. The determinant is one, so inclusion is sufficient. This proves p^H works; the integer return times form a subgroup, hence the least positive return is some p^e.

Suppose p^e works. Every length-p^e jump is nonincreasing. For a positive-rise jump of length j>p^e, split j=k p^e+r into k full jumps followed by the remainder r. The remainder must be positive and has at least the original rise. Also v_p(r)=v_p(j), so its matrix entry requires e≥v_p(j)+w_(i+j)−w_i. For j≤p^e the bound follows directly. This proves necessity, even though entries of large index vanish at the candidate power.

A fixed injective endpoint map over Q_p cancels from equality of these exact image lattices; reduction modulo a fixed precision is different. The theorem does not assert the manuscript source is diagonal in jet coordinates. The [common-kernel stack test](https://github.com/eliottcassidy2000/math/blob/d5951ba545f97f80679d75f18ad4e2da452723de/research/hadamard-bsd-common-kernel-jet-stability-stack-test.md) instead tests the actual source, if supplied.

**Fast computation.** At residue level k, eligible pairs match modulo p^k and differ in the next digit. Scan the indices left to right; retain the two lowest previous heights from distinct next digits in each residue. The lowest eligible height gives the largest rise ending at the current index. This evaluates H in O(t(1+log_p t)) comparisons and O(t) storage. The replay compares the scan, the formula and exact binomial checks on 39,348 arrays.

```js
function bin(n,j){if(BigInt(j)>n)return 0n;let z=1n;for(let i=1n;i<=j;i++)z=z*(n-i+1n)/i;return z;}
function v(x,p){if(!x)return Infinity;let r=0;while(x%p===0n){x/=p;r++}return r;}
function profile(p,a,h){let H=0;for(let j=1;j<h.length;j++)for(let i=0;i+j<h.length;i++){const w=a*j+h[i+j]-h[i];if(w>0)H=Math.max(H,w+v(BigInt(j),p));}return H}
function exactTest(p,a,h,e){for(let j=1;j<h.length;j++)for(let i=0;i+j<h.length;i++)if(v(bin(p**BigInt(e),j),p)<a*j+h[i+j]-h[i])return false;return true;}
function fast(p,a,h){
 let H=0;
 for(let g=1,k=0;g<h.length;g*=p,k++){
  const lows=Array.from({length:g},()=>[]);
  for(let j=0;j<h.length;j++){
   const a0=lows[j%g], child=Math.floor(j/g)%p, w=a*j+h[j];
   const prev=a0.find(x=>x[1]!==child);
   if(prev&&w>prev[0])H=Math.max(H,w-prev[0]+k);
   const i=a0.findIndex(x=>x[1]===child);
   if(i>=0){if(w<a0[i][0])a0[i][0]=w;}else a0.push([w,child]);
   a0.sort((x,y)=>x[0]-y[0]);if(a0.length>2)a0.pop();
  }
 }
 return H;
}
let n=0;
for(const p of [2n,3n,5n,7n])for(const a of [1,2,3])for(let t=1;t<=7;t++)for(let m=0;m<3**t;m++){
 const h=Array.from({length:t},(_,i)=>Math.floor(m/3**i)%3-a*i);
 const e=profile(p,a,h);
 if(e!==fast(Number(p),a,h)||!exactTest(p,a,h,e)||e>0&&exactTest(p,a,h,e-1))throw Error([p,a,h,e]);
 n++;
}
if(profile(2n,1,[6,6,4,4,2,2,0])!==1)throw Error("example");

console.log(n);
```
