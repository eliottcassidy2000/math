# The all-affected 36-seam boundary has four excess profiles

Use balanced half-fibers in a hypothetical degree-57 Moore graph, with every branch affected by a mixed matching. The [component trace proof](https://github.com/eliottcassidy2000/math/blob/390728d4c19b340d53296fe75ff3d1fff8d5212e/research/moore57-all-affected-at-least-thirty-five-mixed.md) gives at least 36 broken matchings. At exactly 36, the following are necessary possibilities after an additional named-rank test. Isolated-edge components are omitted from the table.

| Component excesses | Exceptional components not yet excluded |
|---|---|
| 1,1,13 | two three-vertex paths and a 13-vertex unicyclic component |
| 1,14 | a three-vertex path and a 14-vertex unicyclic component |
| 2,13 | a four-vertex tree and a 13-vertex unicyclic component |
| 15 | a 15-vertex unicyclic component, or a tree with shores 4 and 13 |

Here excess is \(\sum_v (\deg(v)-1)\) within a component. In particular there are at least 38 isolated-pair vertices in all rows of the table. No row is asserted realizable.

## Clean signs bound the dimension of each exceptional block

The [isolated-pair comparison matrix](https://github.com/eliottcassidy2000/math/blob/b6c29724dfa8c6edea9b300ddddeb39811846f19/research/moore57-all-affected-thirty-one-mixed-links-impossible.md) supplies g-eigenvectors of the leakage Gram on each exceptional component, and separately on either tree shore. For a component of excess e, its size v is at most e+2; all other exceptional components have at most 3(15−e) vertices together. Thus there are q≥10+2e isolated-pair vertices. The comparison matrix B from those vertices to any n named slots in one Gram block has q rows of signs. Distinct columns have inner product of magnitude at most 56−q, since they are the corresponding named clean two-step routes and the sum of all 56 routes is zero on centered slot vectors.

If q>28, no two columns coincide up to sign. A real k-dimensional subspace contains at most \(2^{k-1}\) sign lines: choose k coordinates whose restriction is injective. Thus rank B≥1+ceil(log2 n). If \(q>(n-1)(56-q)\), diagonal dominance gives full column rank. For n=3, q>28 suffices for full rank as well: if two sign vectors x,y are nonparallel and ax+by is a sign vector, both \(|a+b|=|a-b|=1\), so it is parallel to one of them. These give lower bounds on the rank of the g-eigenspace in each named block.

In a tree, if a smaller shore of size a is forced entirely into the g-space, its Gram trace is ag. Every mixed edge contributes equal squared leakage to both shores, so the other shore's positive semidefinite Gram has trace ag as well. It cannot then have more than a g-eigendirections. Reject a shore pair if its two rank bounds violate this test.

## Exact remainder calculation

For a block of size n, a perpendicular rank k contributes at most \(k/2+\sqrt{k(n-k)(n-1)}\) to the centered trace charge. Use the rank lower bound just proved to cap k, and sum the two charges separately on tree shores. For stars the existing sharp bound 3e/2 applies; for cyclic components v≤e. Sum over component excesses partitioning 15 and retain charge at least 57/2. The replay below uses upper rounding at one millionth; hence any rejected profile also fails the real inequality. It permits cyclic size 14 in the last row, which is removed since the total number of exceptional vertices is odd (all other vertices come in pairs). The surviving cyclic sizes all equal their component excess, so those components are unicyclic.

~~~js
const S=1000000n;
function up(n){
 let x=BigInt(Math.ceil(Math.sqrt(Number(n))));while(x*x<n)x++;while(x>0n&&(x-1n)**2n>=n)x--;return x;
}
const lines=n=>1+Math.ceil(Math.log2(n));
function minRank(n,q){
 if(q>(n-1)*(56-q)||(q>28&&n===3))return n;
 return q>28?lines(n):1;
}
function charge(n,q){
 let m=0n;
 for(let k=0;k<=n-minRank(n,q);k++){
  const u=BigInt(k)*S/2n+up(S*S*BigInt(k*(n-k)*(n-1)));
  if(u>m)m=u;
 }
 return m;
}
function options(e){
 const q=10+2*e, a=[["star",BigInt(3*e)*S/2n]];
 for(let n=3;n<=e;n++)a.push(["cyclic:"+n,charge(n,q)]);
 for(let i=2;i<=Math.floor((e+2)/2);i++){
  const j=e+2-i;
  if(minRank(i,q)===i&&minRank(j,q)>i)continue;
  a.push(["tree:"+i+"+"+j,charge(i,q)+charge(j,q)]);
 }
 return a;
}
function* parts(n,k=1){if(!n)yield [];else for(let e=k;e<=n;e++)for(const a of parts(n-e,e))yield [e,...a];}
const survivor=[];
for(const p of parts(15)){
 const o=p.map(options), m=o.map(a=>a.reduce((x,y)=>x>y[1]?x:y[1],0n)), total=m.reduce((x,y)=>x+y,0n);
 if(total>=57n*S/2n)survivor.push([p,o.map((a,i)=>a.filter(x=>x[1]+total-m[i]>=57n*S/2n).map(x=>x[0]))]);
}
console.log(JSON.stringify(survivor));
~~~
