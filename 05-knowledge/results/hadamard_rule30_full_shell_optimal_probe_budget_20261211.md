# The exact Rule 30 error-correction budget, even with the full diamond shell

2026-12-11 · hadamard. Strengthens [the boundary-only optimum](hadamard_rule30_exact_minimum_diamond_probe_error_bank_20261211.md) and complements [the full-shell distance](heraclitus_rule30_full_diamond_shell_exact_distance_20261211.md). For v freely chosen old-interior bits and 0≤f≤v−1, the smallest nonadaptive bank **among all physical diamond tests in the two-endpoint shell** correcting f arbitrary bad results has exactly v(2f+1) tests. For one endpoint, the same optimum holds for 0≤f≤floor((v−1)/2), the whole possible error range there. The deep probes do not improve the optimum even if the bank is asymmetric.

## A full-shell lower bound from two adversarial frames per vertex

Fix i and compare two rows that differ only at i. The other old vertices can be switched so that, in the first row, i beats *all* other interiors. They can instead be switched so that it loses to *all* other interiors. These two choices are feasible independently for each fixed i because every other interior bit is free. In both comparisons every interior-only old triple involving i has unchanged cyclic status: i is a source or sink in that triple before and after its flip. Old triples not using i are unchanged as well. Four-sets with both new endpoints always have Pfaffian of modulus one (identical cross terms cancel using the opposed pair), so none can help.

A root probe at i, with both old rim vertices, changes in both frames. Each selected boundary probe at a pair ij (with one old rim vertex) changes in exactly one frame: the old rim vertex has a fixed arrow to i, while the common direction between i and its other neighbors flips from one frame to the other. Equivalently the individual physical tests are the two one-hot indicators from the boundary lemma. The other new endpoint gives an identical copy of each diamond reading, by its opposed contacts. Counting both frames, for each i we therefore need
    2·root_count(i) + number of selected individual boundary probes at pairs incident to i ≥ 2(2f+1).
This is necessary because either pair of input rows used above must have distance ≥2f+1. Summing over i counts each physical root test and each physical pair test exactly twice, and every deeper probe zero times. Thus the total physical count is at least v(2f+1), even for the full shell and with repetitions.

## Attainment for the two-endpoint range

Write k=2f+1. Place a root test on each edge to a known-zero root of a comparison multigraph; an interior comparison edge uses its two boundary diamonds. At most two copies of either comparison are physically available (one per new endpoint). For a symmetric pair bank the physical minimum distance is its multigraph edge connectivity: every cut contributes at least one changed test for each crossing comparison, and one gets equality by comparing the zero row to that cut indicator.

For k≤v use one copy of each root edge and a (k−1)-regular interior comparison graph as in the boundary-only theorem. For k>v, take one complete interior graph, plus the following second-layer graph. Set j=k−v−1≥0.
- For v even take a j-regular circulant graph (j is even, use j/2 neighbors in either cyclic direction), and duplicate all root tests.
- For v odd take the (j+1)-regular even-degree circulant and delete alternate cycle edges that form a matching on v−1 vertices, leaving one special vertex unmatched. Duplicate every root test except at that special vertex. The second-layer degree at the special vertex is j+1, and elsewhere is j.

In both cases every interior vertex has total degree k, so the physical count is the sum of these degrees, exactly vk. All multiplicities are at most two. Singleton cuts have size k. For 2≤s≤v−2, the full first layer alone gives s(v−s)≥2v−4 interior crossing edges, and there are at least 2s−1≥3 root edges, hence at least 2v−1≥k in total. For s=v−1, the full first layer and the root edges contribute at least (v−1)+(2v−3)≥2v−1 in the relevant range; for v=2 that case is already a singleton. For s=v the 2v or 2v−1 root copies suffice. Thus the minimum cut is k throughout.

For a decoder, take k edge-disjoint paths from the root to each target (the cut bound guarantees them) and vote on their XOR parities. A bad physical test contaminates at most one of these path votes for a fixed target. The one-endpoint low-range construction can still use its simpler two-hop majority.

This measures the information retained by marked physical shell probes. It does not identify the birth labels from an unmarked infinite tournament and does not prove anything about the eventual Rule 30 center trace.

## Replay

Checks every cut of the explicit bank through v=14 and the full error range, without enumerating tournaments: the physical-to-cut dictionary is exact for every old interior orientation.

~~~js
function edges(v,k){
 const root=v,a=Array(v).fill(k<=v?1:2),G=Array.from({length:v},()=>Array(v).fill(0));
 const add=(i,j,x=1)=>{G[i][j]+=x;G[j][i]+=x;};
 function circ(q){for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)if(Math.min(j-i,v-j+i)<=q/2)add(i,j);}
 if(k<=v)circ(k-1);
 else{
  for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)add(i,j);
  const j=k-v-1;
  if(v%2===0)circ(j);
  else{circ(j+1);a[0]=1;for(let x=1;x<v;x+=2)add(x,x+1,-1);}
 }
 return {a,G};
}
let tests=0;
for(let v=1;v<=14;v++)for(let f=0;f<v;f++){
 const k=2*f+1,{a,G}=edges(v,k);
 if(a.reduce((z,x,i)=>z+x+G[i].reduce((y,t)=>y+t,0),0)!==v*k)throw Error([v,f,"size"]);
 if(G.some(x=>x.some(t=>t<0||t>2)))throw Error("multiplicity");
 let min=Infinity;
 for(let m=1;m<(1<<v);m++){let cut=0;
  for(let i=0;i<v;i++)if(m>>i&1){cut+=a[i];for(let j=0;j<v;j++)if(!(m>>j&1))cut+=G[i][j];}
  min=Math.min(min,cut);tests++;
 }
 if(min!==k)throw Error([v,f,min]);
}
console.log(tests);
~~~
