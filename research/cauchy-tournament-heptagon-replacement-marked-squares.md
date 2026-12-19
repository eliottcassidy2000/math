# From pentagon hexagons to heptagon octagons: the marked square census

A cyclic order on n labeled tournament vertices is **tight** here if all forward step-one and step-two arcs exist. Its n single deletions are directed (n−1)-cycles. Consecutive deletions differ by one replacement, so they trace a simple n-cycle in the replacement graph. They need not be a whole connected component. This distinction starts to matter past [Neményi's six-vertex hexagon classification](https://github.com/eliottcassidy2000/math/blob/f07cb1cc9ca9ff87d37498b6945ed1b7c521c796/research/pentagon-replacements-six-vertex-hexagon-classification.md), and parallels [Shannon's separation of the named hexagon and extra paths](https://github.com/eliottcassidy2000/math/blob/ed33ff8bfaae9cfbed4fdb40c352994c222761a8/research/pentagon-replacement-graphs-six-tournament-vertices.md). The n=8 row is a finite characteristic-seven comparison for the [named p-cycle replacement statistic](https://github.com/eliottcassidy2000/math/blob/dfa904e1498ca52196646f41c44c66b199d34f61/research/euler-shifted-tournament-resonance-next-coefficient.md).

## Exact census

Fix the cyclic order 0,1,...,n−1. The arcs at circular gaps 1 and 2 consume 2n slots. Enumerate only the remaining chord bits. The number of completions by total number k of tight orders is:
```
n    free bits    k=1    k=2    k=3
6        3          8      0      0
7        7        127      0      1
8       12       3832    224     40
```
The exceptional n=7 board is the circulant with steps 1,2,4 modulo seven. Doubling rotates the three tight directions. Its three marked heptagons carry disjoint deletion cycles and sit in separate components. This middle-size identity is an independent combinatorial comparison, not an identification of p=5 with p=7.

At n=8, distinct tight orders never share a directed heptagon among their deletions (304 ordered comparisons with the fixed order). However they may **share a connected component**. For k=2, 128 fixed-order completions put both marked octagons together, 96 keep them separate. For k=3, eight put all three together and 32 keep them pairwise separate. No two-plus-one partition appears. Chord mask 793 is an explicit 36-vertex component containing three disjoint marked octagons; mask 812 instead has its marked octagons in three components. The mask ranks free unordered pairs lexicographically and sets a bit when the greater label points to the lesser.

The labeled counts follow by double counting marked orders: multiply each fixed-order entry by (n−1)!/k. At n=8 this gives 19,313,280 with one tight order, 564,480 with two and 67,200 with three. There are 496 isomorphism types: 479 with a single order, 14 with two, and three with three. Of the three-order types, the connected example has automorphism order 3; the two separate types have group orders 1 and 3. This does not enumerate arbitrary replacement components or assert that every simple octagon arises from a tight order.

## Why the finite certificate suffices

Any tournament with a tight order becomes one of the fixed-order completions under a relabeling. Independently test every rooted cyclic permutation for a consistent orientation of each of its step-one and step-two arcs. The alternative search extends a path only when both last arcs into its new endpoint exist, then tests the three wrap arcs. These two methods return the same complete marked count for each completion. The replacement breadth-first search runs on directed (n−1)-cycles normalized by a rotation to their least label; a swap is legal iff the incoming and outgoing arcs of the changed slot exist. Isomorphism canonicalization minimizes the adjacency word over all tight orders and their rotations. Every isomorphism preserves the set of tight orders, so this small minimum is a complete isomorphism test within the census. Its attaining-order multiplicity is the automorphism size: the unique coordinate bijection for each attaining order gives a distinct self-map after composing with a fixed inverse attaining map.

```js
function census(n){
 const full=(1<<n)-1, edges=[];
 const A0=Array.from({length:n},(_,i)=>(1<<((i+1)%n))|(1<<((i+2)%n)));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!((A0[i]>>j&1)||(A0[j]>>i&1)))edges.push([i,j]);
 const all=[], key=w=>{const i=w.indexOf(Math.min(...w));return w.slice(i).concat(w.slice(0,i)).join("");};
 function perms(w,s){if(!s.length){all.push(w);return;}for(const x of s)perms([...w,x],s.filter(y=>y!==x));}
 perms([0],Array.from({length:n-1},(_,i)=>i+1));
 const hist={},overlap={},components={},examples={},types=new Map(),independent=Array(1<<edges.length).fill(0);
 for(const w of all){
   let mask=0,value=0,ok=true;
   for(let i=0;i<n&&ok;i++)for(let j=1;j<=2;j++){
     const a=w[i],b=w[(i+j)%n];if(A0[b]>>a&1){ok=false;break;}
     if(A0[a]>>b&1)continue;
     const k=edges.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
     mask|=1<<k;if(a>b)value|=1<<k;
   }
   if(ok)for(let m=0;m<independent.length;m++)if((m&mask)===value)independent[m]++;
 }
 for(let m=0;m<independent.length;m++){
   const A=A0.slice();edges.forEach(([i,j],k)=>{if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;});
   const found=[];
   const dfs=(w,used)=>{const p=w.at(-1),q=w.at(-2);
    if(used===full){if((A[p]&1)&&(A[q]&1)&&(A[p]&(1<<w[1])))found.push(w);return;}
    let s=A[p]&(w.length>1?A[q]:full)&~used;
    for(;s;s&=s-1){const b=s&-s;dfs([...w,31-Math.clz32(b)],used|b);}
   };
   dfs([0],1);
   if(found.length!==independent[m])throw Error("independent order check");
   hist[found.length]=(hist[found.length]??0)+1;
   const values=found.flatMap(w=>w.map((_,j)=>{
 const v=w.slice(j).concat(w.slice(0,j));let t=0;
 for(let i=0;i<n;i++)for(let h=i+1;h<n;h++)t=2*t+(A[v[h]]>>v[i]&1);
 return t;
 }));
 const canon=Math.min(...values), aut=values.filter(x=>x===canon).length;
 if(!types.has(canon))types.set(canon,{k:found.length,aut});
 const type=types.get(canon);
 if(found.length<2)continue;
   const sets=found.map(w=>new Set(w.map(x=>key(w.filter(y=>x!==y)))));
   const q=sets[0];
   for(const S of sets.slice(1)){const k=[...S].filter(x=>q.has(x)).length;overlap[k]=(overlap[k]??0)+1;}
   const start=found[0].slice(1),seen=new Set([key(start)]),Q=[start];
   for(const w of Q){
      let spare=0;while(w.includes(spare))spare++;
      for(let i=0;i<w.length;i++){
        const p=w[(i+w.length-1)%w.length],s=w[(i+1)%w.length];
        if(!(A[p]>>spare&1)||!(A[spare]>>s&1))continue;
        const v=w.slice();v[i]=spare;const z=key(v);
        if(!seen.has(z)){seen.add(z);Q.push(v);}
      }
   }
   const attached=sets.filter(S=>[...S].every(x=>seen.has(x))).length;
   const h=found.length+":"+attached;components[h]=(components[h]??0)+1;type.attached=attached;examples[h]??={m,orders:found,componentSize:Q.length};
 }
 const unlabelled={};
 for(const {k,aut,attached} of types.values()){const s=[k,attached??1,aut].join(":");unlabelled[s]=(unlabelled[s]??0)+1;}
 return {n,free:edges.length,hist,overlap,components,examples,unlabelled};
}
console.log([6,7,8].map(census));
```
