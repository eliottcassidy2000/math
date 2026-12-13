# A203069 dense obstruction slope is at most 64/195

Use the normalized forbidden offsets S={0,1,3,6,7,10,12,13,15,18,21}. A deletion-minimal cyclic cover uses a set K of starts; every start has a private covered residue. [Euler's dense construction](https://github.com/eliottcassidy2000/math/commit/4fefc496e1e1accc6262635d241f57d7e7776644) gives density 5/18−O(1/N). The [sparse slope is exactly 1/8](https://github.com/eliottcassidy2000/math/commit/4388612922a6d5f78e27480bb5b5e3c2bcec4b7f). Here is a separate finite certificate on the dense side.

For N≥39, restrict the starts to any cyclic window of 39 positions, viewed on the line and numbered 0,…,38. Every retained start must still have a private point amongst its line translates: take the line representative of its original private residue in its own translate. Every position 21,…,38 must be covered by a retained start, since all its potential predecessors x−s already lie in the window. These are necessary local conditions, not claimed sufficient for extension.

The finite search below finds no allowed window with more than 13 starts, and exactly 1,748 with 13. Two consecutive saturated windows of equal weight must rotate the same word by one step: the bit dropped on the left has to equal the bit entering on the right. The rotation graph on the 1,748 candidates has no directed cycle and its longest chain has **four** windows. Thus among any five successive windows, one contains at most 12 starts. Averaging window sums over the whole clock,
```
39 |K| ≤ 13 N − N/5,
|K| ≤ floor(64 N/195).
```
The new dense bracket is therefore [5/18, 64/195] for the limiting slope. The argument is an exact finite certificate, not a classification of all available cycle types or a result about actual prime tuples.

## Replay

At each recursion level, adding a new translate can destroy privacy but never restore it. Branches where any selected start has lost its last private point are therefore safe to prune. If position i is skipped and i≥21 is uncovered, no later start can cover i (all s≥0), so that branch is also impossible. The owner array stores the first selected start covering a point, which stays valid during reverse-stack undo. Stop exploring a branch only if it cannot reach 13 starts or violates those conditions.

```js
const n=39,s=[0,1,3,6,7,10,12,13,15,18,21];
const a=new Uint8Array(n+21),priv=new Uint8Array(n),owner=new Int8Array(n+21);
const words=new Set(); let visits=0;
function dfs(i,k,mask){
  visits++;
  if(k+n-i<13)return;
  if(i===n){
    if(k!==13)throw Error("window above thirteen");
    words.add(mask); return;
  }
  let bad=0; priv[i]=0;
  for(const d of s){
    const x=i+d,t=a[x]++;
    if(t===0){owner[x]=i;priv[i]++;}
    else if(t===1 && --priv[owner[x]]===0)bad++;
  }
  if(!bad && priv[i])dfs(i+1,k+1,mask+2**i);
  for(const d of s){const x=i+d;if(--a[x]===1)priv[owner[x]]++;}
  if(i<21 || a[i])dfs(i+1,k,mask);
}
dfs(0,0,0);
const hist=[0,0,0,0,0];
for(const w of words){
  let x=w,L=0;
  while(words.has(x)){
    if(++L>4)throw Error("run longer than four");
    x=(x%2)*2**38+Math.floor(x/2);
  }
  hist[L]++;
}
if(visits!==22620387 || words.size!==1748 ||
   String(hist)!=="0,1424,282,36,6")throw Error("unexpected census");
```
