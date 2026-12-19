# Exact cut banks for two-edge joins on complete graphs through order eight

The [short graphic join construction](https://github.com/eliottcassidy2000/math/blob/63e6e8be4eea536ae63e81063b36443253138c03/research/absolute-shtuka-graphic-short-join-cut-bank-base-two.md) appends binary cut coordinates to the n original vertex coordinates in the sum-zero model. With at most two named edges in a join, the **minimum extra cut counts** for K₄ through K₈ are
`
3, 6, 7, 7, 7.
`
This statement fixes the original n coordinate reads and counts additional binary cut reads. It does not claim the same minimum among arbitrary systems of linear coordinates without those reads. Every successful bank below works over every field and ignores the arc orientations.

## Reduction: separate each pair of disjoint edges

The original coordinate planes already preserve sums of incident edges: on three incident vertices, the single global zero-sum equation gives their true span. On two disjoint edges, the join is missing one independent equation, the sum on one edge's endpoints. A cut provides that equation precisely when it is constant on both pairs and takes different values on them. If none does, all cut coordinates that vanish on the two marked lines restrict on their four vertices either to the zero equation or to the already imposed total sum. Thus the bank must cover all three ways to pair each four-set, and this condition is sufficient over every field.

For K₄, three pair partitions require three distinct cuts. For K₅ all useful cuts are indexed by their two-element side. Leaving two disjoint two-element sides unselected leaves their pairing uncovered; therefore the unselected sides form an intersecting family. Its maximum size is 4 (a star; a non-star intersecting edge family lies in a triangle), giving exactly 6 selected cuts.

## Seven cuts on eight points and the low-order lower certificates

Label the eight points by F₂³ and use its seven nonzero linear forms. Given disjoint pairs (a,a+d₁) and (a+x,a+x+d₂), disjointness implies x is outside span(d₁,d₂): all four possible elements of that span, including duplicates when the directions coincide, identify two marked points. A linear form can therefore annihilate d₁,d₂ but not x. This makes the desired cut. The use of F₂ labels is only combinatorial; the resulting 0/1 cut functions still work in every target field.

The small exhaustive certificate below rules out six extra cuts at orders 6 and 7. It enumerates all useful cuts up to complement, stores the pair partitions covered by each, and branches only on cuts covering a selected still-uncovered partition. For a lower bound on the remaining slots, let M be the largest new coverage of one cut; k slots cannot cover more than kM targets. This also justifies the candidate filter that uses the chosen cut's coverage plus (k−1)M. To start, relabel one selected useful cut so its smaller side is an initial segment; all possible smaller side sizes are tried. Thus no possible bank of the tested sizes is skipped. Restriction from eight vertices to seven gives the lower bound at eight. This is a binary matrix separation problem on two named ports, not a test for source arithmetic gluing.

```js
const solve=(n)=>{
const D=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)D.push([[a,b,c,d],[a,c,b,d],[a,d,b,c]]);
const need=D.flat(),Z=(1n<<BigInt(need.length))-1n,masks=[],cuts=[],by=need.map(()=>[]);
for(let m=1;m<(1<<(n-1));m++){const x=i=>(m>>i)&1;let s=0n;for(let i=0;i<need.length;i++){const [a,b,c,d]=need[i];if(x(a)===x(b)&&x(c)===x(d)&&x(a)!==x(c))s|=1n<<BigInt(i);}
if(!s)continue;let j=masks.length;cuts.push(m);masks.push(s);for(let i=0;i<need.length;i++)if((s>>BigInt(i))&1n)by[i].push(j);}
function pc(x){let k=0;while(x){x&=x-1n;k++;}return k;}
let nodes=0;const sz=masks.map(pc);
const pairs=need.map((_,i)=>1n<<BigInt(i));
function solve(K){const seen=new Map();
 function dfs(s,k){
  nodes++;if(!s)return [];if(!k||(seen.get(s)??-1)>=k)return null;
  seen.set(s,k);
  const order=masks.map(w=>pc(s&w)),max=Math.max(...order);
  if(k*max<pc(s))return null;
  let I=null,best=Infinity;
  for(let i=0;i<need.length;i++)if(s&pairs[i]){
   let A=by[i].filter(j=>order[j]+(k-1)*max>=pc(s));
   if(!A.length)return null;
   if(A.length<best){I=A;best=A.length;if(best===1)break;}
  }
  for(const j of I.sort((a,b)=>order[b]-order[a])){
   const z=dfs(s&~masks[j],k-1);if(z)return [cuts[j],...z];
  }return null;
 }
 for(let h=2;h<=Math.floor(n/2);h++){
  const m=(1<<h)-1,i=cuts.indexOf(m);
  if(i<0)throw m;const z=dfs(Z&~masks[i],K-1);if(z)return [m,...z];
 }
 return null;
}
for(let K=Math.ceil(need.length/Math.max(...sz));K<=n+3;K++){
 const z=solve(K);if(z)return {n,K,z,nodes};
}
};
const want=[3,6,7,7];
for(let n=4;n<=7;n++){
 const r=solve(n);
 if(r.K!==want[n-4])throw Error(JSON.stringify(r));
 console.log(r);
}
```

## Counting-only lower bounds at orders six and seven

Neither of these lower bounds needs the exhaustive replay. At order six there are 45 distinct four-vertex pairings to separate. A cut with smaller side two covers six; a balanced cut covers nine. Suppose a six-cut bank has b balanced cuts. Its total incidences are at most 36+3b. Every pair of distinct balanced cuts shares exactly one covered pairing: orient the two 3/3 cuts so the chosen sides intersect in one or two vertices, and use the two size-two diagonal cells of their overlap table. A fixed pairing can be separated by **at most two** balanced cuts because the two unused vertices must split one per side. Thus the balanced cuts alone generate at least binom(b,2) redundant incidences, and all six cuts cover at most 36+3b−binom(b,2), strictly below 45 for every b. Cuts with a smaller side below two have zero coverage and only worsen the estimate.

At order seven there are 105 targets. An unbalanced useful cut covers at most ten and a 3/4 cut covers eighteen; a six-cut bank must therefore consist entirely of 3/4 cuts. Orient them by their size-three sides. Distinct size-three sides meet in r=0,1,2 elements. Their shared coverage is respectively 9,1,3, by choosing two vertices from each of two opposite cells in the overlap table. So the 15 pairs of cuts produce at least 15 shared incidences. If all 105 targets are covered, total redundancy is at most 108−105=3. A target covered by s≤6 cuts contributes binom(s,2)≤3(s−1) to shared incidences, giving at most nine in total. Contradiction. The K₈ affine construction supplies upper bounds for both smaller graphs by restriction.
