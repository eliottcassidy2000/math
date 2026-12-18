# A balanced width-39 bank needs at least three rows outside the minimum-lift carrier

The [minimum-lift support theorem](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) takes the union U of all 12 nonnegative fully Fano-invariant eightfold lifts. It has 1,204 permutations in 16 marked orbits. The prior theorem excludes completing the forced transport target D with zero or one row outside U. This note excludes **exactly two** outsiders as well, even when the resulting bank has no Fano symmetry.

The candidate bank is a set, not a multiset: [every permutation touches a cell of D with demand one](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md). Choose the outsider whose orbit comes first in a fixed ordering (choose either if the orbits coincide) and carry it to its orbit representative P. Discard a possible second outsider Q if it shares a unit-demand cell with P. The other 30,713 representative-first candidates can be reduced to 24,234 tests by the stabilizer of P: keep the lexicographically least representative of each orbit of Q under that stabilizer. This count can include redundant unordered tests, which does not affect the exclusion.

For each remaining pair, subtract their two transport columns from D and fill the residual using rows of U at most once. Branch on the cell with fewest remaining choices for its full residual demand. Whenever a cell fills, block all still-unselected rows touching it. Reject a branch if a cell has fewer active rows than its demand. This is an exhaustive exact-cover recursion with prescribed multiplicities one and two; it took 106,104 recursive nodes total and returned no supported completion. So every balanced width-39 bank must use at least three rows not present in any of the minimum full-Fano lifts. The obstruction applies to this rounding carrier, not to the [39–45 anchored bracket](https://github.com/eliottcassidy2000/math/blob/a786172bca9889685a3252d197bab34cce1464ee/research/septenary-anchored-rainbow-45-permutation-cover.md) as a whole.

## Replay

Use the minimum-lift support replay through `if(is.size!==16||all.length!==1204)` to generate `C, GA, act, desired, cells, all, is`. Then append:

```js
const O=[...C.keys()].map(k=>{const P=[...k].map(Number);return [...new Map(GA.map(g=>{const Q=act(P,g);return [Q.join(""),Q]})).values()]});
const CC=all.map(cells), T0=Array.from(desired), H=T0.map(()=>[]);CC.forEach((c,i)=>c.forEach(k=>H[k].push(i)));const len=H.map(a=>a.length);
function make(){
const T=T0.slice(), active=len.slice(), blocked=new Int16Array(all.length);let nodes=0;
function kill(i){if(!blocked[i]++)for(const k of CC[i])active[k]--;}
function up(i){if(!--blocked[i])for(const k of CC[i])active[k]++;}
function dec(k){if(--T[k]===0)for(const r of H[k])kill(r);}
function inc(k){if(T[k]++===0)for(const r of H[k])up(r);}
function f(){
 nodes++;
 let c=-1,s=1e9;
 for(let k=0;k<T.length;k++)if(T[k]){const h=active[k];if(h<T[k])return false;
   const z=T[k]===1?h:h*(h-1)/2;if(z<s){s=z;c=k;}
 }
 if(c<0)return true;
 const A=H[c].filter(i=>!blocked[i]);
 function go(a){
  if(T[c]===0)return f();
  for(let b=a;b<A.length;b++){
    const i=A[b];if(blocked[i])continue;
    kill(i);for(const k of CC[i])dec(k);
    const ans=go(b+1);for(const k of CC[i])inc(k);up(i);
    if(ans)return true;
  }
  return false;
 }
 return go(0);
}
return (u,v)=>{nodes=0;for(const k of u)dec(k);for(const k of v)dec(k);const ok=f();for(const k of v)inc(k);for(const k of u)inc(k);return [nodes,ok]};
}
const X=make(),rows=O.map(L=>L.map(cells)), keysO=O.map(L=>L.map(P=>P.join("")));
let pairs=0,regular=0,nodes=0;
for(let i=0;i<O.length;i++)if(!is.has(i)){
 const P=O[i][0],pkey=P.join(""),u=rows[i][0],bad=new Set(u.filter(k=>desired[k]===1));
 const stab=GA.filter(g=>act(P,g).join("")===pkey);
 for(let j=i;j<O.length;j++)if(!is.has(j))for(let k=0;k<O[j].length;k++){
   if(i===j&&k===0)continue;
   const v=rows[j][k];if(v.some(t=>bad.has(t)))continue;
   regular++;
   if(stab.some(g=>act(O[j][k],g).join("")<keysO[j][k]))continue;
   pairs++;const [h,ok]=X(u,v);nodes+=h;if(ok)throw Error('surviving pair '+pkey+' '+keysO[j][k]);
 }
}
if(pairs!==24234||regular!==30713||nodes!==106104)throw Error(JSON.stringify({pairs,regular,nodes}));
```
