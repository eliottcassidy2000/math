# How many concurrence marks restore the lost sixth slot?

[Cauchy's marked Clebsch incidence dictionary](https://github.com/eliottcassidy2000/math/commit/fb17d652943d93d72256ee02703ba0429b747725) restores an S₅ action from the larger rational-line graph by distinguishing the five planar nonconcurrent triples from the ten concurrent triples. The whole mark table is not necessary. To locate the distinguished symbol ∞, the exact worst-case costs are:

| Allowed wrong readings | Adaptive | Predetermined |
|---|---:|---:|
| None | 3 | 4 |
| One | 6 | 7 |

One test asks whether a particular rational triangle is physically nonconcurrent. Repeated tests are allowed with at most one bad answer in total, though the optimal predetermined bank below uses no repeats. Finding ∞ restores the geometric slot stabilizer; this does not resolve the separate common Galois row exchange on the twelve nonrational lines.

## Read the query set from the bare graph

The fifteen rational lines correspond to perfect matchings of K₆. Each rational graph triangle consists of the three matchings containing one common edge, as in Cauchy's exact replay. Two such triangles are disjoint as triples of lines iff their associated edges share a slot. Thus the triangle disjointness graph is the line graph of K₆. Its size-five cliques are exactly the six edge stars: a pairwise incident edge family without a common vertex has at most three edges. These six cliques are perceptible before testing any concurrence. Each triangle belongs to exactly two stars, and is nonconcurrent iff one of its two stars is the distinguished ∞. A physical test is therefore precisely a two-candidate membership query on six possible labels.

## Exact budgets

With no errors, two bits cannot recover six labels. In three queries first test any pair, test a pair of the four others if needed, then split the remaining pair using an excluded label. In a predetermined bank of length three, the six distinct signatures would require total weight at least 0+1+1+1+2+2=7, but the three edges supply total weight six. The four edges of a star on five labels, leaving one isolated, yield the signatures 0000,1111, and the four singleton bits.

With one error and q adaptive binary queries each label has q+1 distinct transcripts (truth or one flipped answer, padded to depth q). The six sets must be disjoint. At q=5 this needs 36 leaves, more than 32. At q=6 the finite state replay below constructs a policy and verifies it for every label and every lie index. Its state is the set A of labels with zero discrepancies and the set B of labels with one; an answering branch keeps compatible labels from both and transfers incompatible labels in A to B. Every branching state uses just a physical pair query. No result against any hidden query type is needed.

For a predetermined bank let d_i be a label's degree in the queried multigraph, and m_ij the edge multiplicity. The distance of labels i,j is d_i+d_j−2m_ij. We need distance at least three. Six queries would give total degree 12. An isolated vertex forces the other five degrees to be at least three. A vertex of degree one forces its sole neighbor to have degree at least four and the other four to have degree at least two, again exceeding 12. Otherwise every degree equals two, and any queried edge has endpoint distance at most two. Seven queries suffice: use 01,02,03,04,15,25,35. The fourteen degree endpoints are realized without repetition and every pair of labels has distance at least three.

This is a finite example of the same distinction as [one-endpoint Rule 30 shell decoding](https://github.com/eliottcassidy2000/math/commit/20cc2a9): choose a query bank to recover a hidden object after passing to unlabeled structure. Here the hidden object is one distinguished slot and the tests are memberships, not generic row parities.

## Replay for the adaptive upper bound

~~~js
const P=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push((1<<i)|(1<<j));
const mem=new Map();
const pc=x=>x.toString(2).replace(/0/g,"").length;
const step=(a,b,t,yes)=>{const m=yes?t:63^t;return [a&m,(b&m)|(a&(63^m))];};
function solve(a,b,k){
 if(pc(a|b)<=1)return true;
 if(!k||pc(a)*(k+1)+pc(b)>2**k)return false;
 const key=[a,b,k].join(",");
 if(mem.has(key))return !!mem.get(key);
 for(const t of P)if([0,1].every(y=>solve(...step(a,b,t,y),k-1))){
  mem.set(key,t);return true;
 }
 mem.set(key,0);return false;
}
if(solve(63,0,5)||!solve(63,0,6))throw Error("budget");
for(let i=0;i<6;i++)for(let flip=-1;flip<6;flip++){
 let a=63,b=0,k=6;
 while(pc(a|b)>1){
  const t=mem.get([a,b,k].join(","));
  if(!t)throw Error("missing query");
  [a,b]=step(a,b,t,Boolean(t&(1<<i))!==(6-k===flip));
  k--;
 }
 if((a|b)!==(1<<i))throw Error("wrong label");
}
~~~
