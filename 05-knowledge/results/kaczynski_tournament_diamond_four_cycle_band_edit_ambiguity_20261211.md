# The fourth sparse diamond band has the first edit-distance ambiguity

The [finite-core bound](./kaczynski_tournament_diamond_next_four_shells_and_finite_cores_20261211.md) reduces the whole band through 4(n-3) to at most four cyclic triangles after source normalization for n>=24. The resulting next six positive diamond counts, following the seven already classified, are:

| count | exact possible free-switch edit distances |
|---:|---|
| 4n-24 | 1 |
| 4n-20 | 2 |
| 4n-18 | 2 |
| 4n-16 | 2 or 3 |
| 4n-14 | 3 |
| 4n-12 | 4 |

The would-be shell 4n-22 is absent. The 4n-16 shell is the first positive diamond count from which one can no longer recover the minimum number of arc edits, even though both values are determined immediately from its bounded core. This is a result about diamond defects, not a resolution of Chan-Pak.

For exactly four cyclic triangles, write e for the number of pairs sharing an edge. As before no four-set can contain three cyclic triangles, so the total diamond weight is 4(n-3)-2e. Each strong component with fewer than five cyclic triangles has at most six vertices, by the score majorization bound. The only strong-core possibilities with four or fewer cyclic triangles are the following, where the entries are (triangle count, edge-overlap count, minimum feedback arcs):

    size 3: (1,0,1)
    size 4: (2,1,1)
    size 5: (3,3,1), (3,2,2), (4,4,2), (4,3,2)
    size 6: (4,6,1), (4,4,2), (4,3,2).

Combine cores by ordinal sum, adding all three coordinates. The two repairs at e=2 come from two size-four cores (distance two), or the path-like three-triangle size-five core plus a separate cyclic triangle (distance three). All remaining weights have the unique distances shown. There is no e=5. Every core can be padded with transitive vertices. The lower feedback bound persists under arbitrary free switches: for a purported repair by fewer than four edits, choose an anchor outside the at most twelve cyclic core vertices and the at most six edit endpoints; n>=24 leaves room. Source-normalizing there preserves both the cyclic core description and the edit set, and the repaired transitive switching class normalizes to a transitive tournament.

### Exact finite replay

This checks all six-or-fewer-vertex cores (at most 32768 tournaments per order). It separately computes the triangle overlap and the feedback optimum by subset recursion, so a mismatch in edit distance cannot be hidden by a score count.

~~~js
const expected={
 3:["1,0,1"],4:["2,1,1"],
 5:["3,2,2","3,3,1","4,3,2","4,4,2"],
 6:["4,3,2","4,4,2","4,6,1"]
};
const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const hist={};
 for(let mask=0;mask<(1<<E.length);mask++){
   const A=new Uint16Array(n);
   E.forEach(([i,j],k)=>{if(mask>>k&1)A[i]|=1<<j;else A[j]|=1<<i});
   const C=[];
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
      if((A[i]>>j&1)===(A[j]>>k&1)&&(A[i]>>j&1)===(A[k]>>i&1))C.push((1<<i)|(1<<j)|(1<<k));
   if(!C.length||C.length>4)continue;
   let strong=true;
   for(let i=0;i<n;i++){
      let s=1<<i;
      for(let a=0;a<n;a++){let u=s;for(let k=0;k<n;k++)if(s>>k&1)u|=A[k];if(u===s)break;s=u;}
      if(s!==(1<<n)-1){strong=false;break;}
   }
   if(!strong)continue;
   let overlap=0;
   for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)overlap+=+(pop(C[i]&C[j])===2);
   const dp=Array(1<<n).fill(99);dp[0]=0;
   for(let s=1;s<dp.length;s++)for(let i=0;i<n;i++)if(s>>i&1){
      const u=s^(1<<i);let c=0;for(let j=0;j<n;j++)if((u>>j&1)&&(A[j]>>i&1))c++;
      dp[s]=Math.min(dp[s],dp[u]+c);
   }
   const key=[C.length,overlap,dp.at(-1)].join(",");hist[key]=(hist[key]||0)+1;
 }
 if(JSON.stringify(Object.keys(hist).sort())!==JSON.stringify(expected[n]))throw Error(n);
 console.log(n,hist);
}
~~~
