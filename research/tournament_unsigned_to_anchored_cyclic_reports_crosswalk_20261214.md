# The C3-to-anchored report refinement

The [October C3 atlas](https://github.com/eliottcassidy2000/math/blob/cfcc2cc550c421d6f594604a7038bac238ac4e8a/05-knowledge/results/a000568_intransitivity_families_20261026/INTRANSITIVITY.md) already records the labeled unsigned report counts 11, 208, 8563 at n=4,5,6 with their full modular-tree fiber formula. The [December signed anchored report](https://github.com/eliottcassidy2000/abstract-structures/commit/c2e89f45539f65d0f39a75ce39c5a051ab83f909) is finer, with counts 38, 728, 26704. [Crosswalk and histograms](https://github.com/eliottcassidy2000/abstract-structures/blob/4df4a4028ba0832d61b271d404db0d036d2d88d4/abstract-concepts/cyclic-triple-deck-to-anchored-cut-clock.md).

Use a skew sign matrix S and a(x,y,z)=S[x,y]+S[y,z]+S[z,x]. The anchor sums determine every a(x,y,z) by telescoping. The unsigned cycle indicator is exactly [|a|=3]. If a fixed unsigned report has p prime nodes, transitive arities k_v and m strong components, the number of distinct anchored reports above it is 2^p·∏k_v!/m: the October theorem counts the boards, while the anchored theorem partitions those boards into free rotations of the same m strong components. Thus the sole change at a transitive root is replacing m! by (m−1)!. Internal transitive order and prime orientation choices remain visible in this refinement.

Replay (n=3,…,6):
```js
for(let n=3;n<=6;n++){
 let E=[]; for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let G=new Map();
 for(let X=0;X<(1<<E.length);X++){
  let S=Array.from({length:n},()=>Array(n).fill(0));
  for(let k=0;k<E.length;k++){
   let [i,j]=E[k];S[i][j]=(X>>k&1)?1:-1;S[j][i]=-S[i][j];
  }
  let c=0,k=0,a=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let l=j+1;l<n;l++){
   let t=S[i][j]+S[j][l]+S[l][i];if(!i)a.push(t);
   c|=+(Math.abs(t)===3)<<k++;
  }
  if(!G.has(c))G.set(c,new Set());G.get(c).add(a.join(","));
 }
 let f={},sum=0;
 for(let x of G.values()){f[x.size]=(f[x.size]||0)+1;sum+=x.size;}
 console.log(n,G.size,sum,f);
}
```
