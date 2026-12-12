# Pentagon gauge codes for quadrilateral reconstruction

The marked triangle bank forgets one orientation bit per lower prime quotient, and the child order at each transitive quotient. [The comparison stencil](https://github.com/eliottcassidy2000/math/commit/5e4dddfb07a26cda851aa3064138633d764662d5) reads either kind of parameter separately. The natural sum of these costs is **not** the exact nonadaptive complexity: the same comparisons can carry many prime-orientation bits at no extra probes.

## A 9-vertex example

Let S be an unknown total order on five labeled vertices. Add two singletons p,q to form a triangle quotient S->p->q->S, with unknown overall direction theta. Enclose this tournament A in another triangle quotient A->r->s->A; fix this exterior direction to normalize global converse. All 2*5! orientations give the same marked triangle data: the coherent triples across each quotient are exactly its transversal triples, and S is transitive.

For a pair x,y in S, the quadrilateral (x,y,r,s) reads the order comparison x->y. The quadrilateral (x,y,p,q) instead reads that comparison XOR theta, with theta=0 for p->q and theta=1 for q->p. Choose an undirected pentagon C on the five labels in S. Read the inner stencil on its five edges and the outer stencil on the other five.

If both guesses for theta yielded valid orders, those orders would disagree on exactly the pentagon edges. This is impossible. The disagreement graph of two total orders is a [permutation graph](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C9E11C37FE3FCB7A88C333E74C9EED01/S0008414X00053074a.pdf/transitive_orientation_of_graphs_and_identification_of_permutation_graphs.pdf). To see the property needed here, orient each disagreement edge in the first order. A directed two-edge path is increasing in the first order and decreasing in the second, so its endpoint chord must also be a disagreement edge. On a chordless cycle of length five this would require the orientations to alternate, which is impossible. Therefore the unique theta guess that yields an order recovers both parameters using ten probes, not eleven.

Ten is optimal for a fixed bank even with no unknown inner sign. A marked quadrilateral can depend on at most one order comparison in S: with three vertices in the module and one outside, no directed cycle crosses the one-way cut, and with all four in S it is transitive. With at most two vertices in S, at most one edge depends on the order. If a fixed bank never reads a particular comparison, swap that pair when consecutive in S. No bank reply changes.

## Many signs for free

Nest k+1 triangle quotients around one bottom order S on m labels: each quotient adds two singleton vertices. Fix the exterior root orientation and leave the other k signs arbitrary. For any S pair the marker using the singleton pair at level j returns its comparison XOR the sign at that level. This holds even through intermediary levels because the entire lower child is a module.

Take k five-subsets of S with pairwise intersection at most one, and fix a pentagon on each. On the five designated edges of the jth pentagon use the jth sign's stencil; use the root stencil for all other pairs. The restriction of the probe replies to the jth five-set contains exactly its pentagon toggles and no other level's toggles: no second five-set contributes a pair inside the first. Thus each sign can be recovered independently by two tests of transitivity on five labels. Then recover the whole order. The optimal fixed cost is still binom(m,2), by the same consecutive-swap lower bound.

For any prime q>=5 take m=5q and label S by {0,1,2,3,4} x F_q. The graphs of all affine functions x |-> ax+b on the five x-values give q^2 such five-sets: distinct lines intersect at most once. Hence any k up to q^2 independent lower-prime signs cost **zero extra probes**. In matrix terms the pentagon edge masks span an F_2-linear code of dimension q^2 in which every nonzero word has an induced C5, so no nonzero word is a difference of two permutation comparison matrices. This conclusion is about a family with known triangle bank and does not assert an optimal bank for every modular hierarchy.

## An exact affine-space refinement

For m=5^d, take the labels to be all points of F_5^d and use **every** affine line as a five-set. Two distinct points determine exactly one such line, so this exhausts the available pair addresses with no overlap. The same construction carries exactly binom(m,2)/10 = m(m-1)/20 distinct assigned phase bits using at most binom(m,2) probes, with independent ten-pair local decoding on each line. This is the maximum possible number of five-sets for this particular pair-disjoint five-set construction, by counting the ten pairs reserved for each local decoder. No optimality over arbitrary codes is claimed.

## Sharp small-board check for one sign per pair

The exact zero-error condition for this restricted model is that every nonempty union of the color supports is a non-permutation graph. Indeed, the union is exactly the difference between the orders that would be needed to collide under the corresponding changed subset of signs. This is necessary as well as sufficient because the signs and the total order are independently free. For m=5 and m=6 exactly **one** free sign can be carried in this model. The following exhaustive check generates every difference of orders, then searches for disjoint non-permutation supports with no permutation union. On 5 labels there are 12 forbidden masks; on 6 there are 3024. The minimum forbidden edge count in both cases is 5. The search uses that measured minimum to justify its remaining-edge bound (the value is 5 here).

```js

function enumM(n){
 const ps=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ps.push([i,j]);
 const ord=[];
 function dfs(a,b){if(!b.length){ord.push(ps.reduce((s,[i,j],k)=>s|((a.indexOf(i)>a.indexOf(j)?1:0)<<k),0));return;}for(const x of b)dfs(a.concat(x),b.filter(y=>y!==x));}
 dfs([],Array.from({length:n},(_,i)=>i));
 const good=new Uint8Array(1<<ps.length);for(const a of ord)for(const b of ord)good[a^b]=1;
 const pc=x=>{let q=0;for(;x;x&=x-1)q++;return q;};
 const bad=[];for(let w=0;w<good.length;w++)if(!good[w])bad.push(w);
 const mink=Math.min(...bad.map(pc));
 let best=[];
 function search(start,span,o,used){if(o.length>best.length)best=o.slice();
  if(o.length+Math.floor((ps.length-pc(used))/mink)<=best.length)return;
  for(let i=start;i<bad.length;i++){
   const x=bad[i];if((x&used)||span.some(w=>good[w^x]))continue;
   search(i+1,span.concat(span.map(w=>w^x)),o.concat(x),used|x);
  }
 }
 search(0,[0],[],0);
 return {n,bad:bad.length,minimum:Math.min(...bad.map(pc)),best:best.map(w=>ps.filter((_,i)=>w>>i&1))};
}
console.log(enumM(5));console.log(enumM(6));

```

## Actual 9-vertex replay

Directly forms the 240 labeled tournaments and evaluates coherent four-cycles in both directions. Output: 240 distinct ten-bit signatures.

```js

function orders(a){
 if(!a.length)return [[]];
 return a.flatMap((x,i)=>orders(a.filter((_,j)=>j!==i)).map(y=>[x,...y]));
}
const pent=new Set(['0,1','1,2','2,3','3,4','0,4']);
const results=new Set();
for(const seq of orders([0,1,2,3,4]))for(const theta of [0,1]){
 const A=Array.from({length:9},()=>Array(9).fill(false));
 const arc=(x,y)=>{A[x][y]=true;A[y][x]=false;};
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)arc(seq[i],seq[j]);
 function wrap(p,q,reverse){
  const edge=(x,y)=>reverse?arc(y,x):arc(x,y);
  for(let v=0;v<p;v++){edge(v,p);edge(q,v);}
  edge(p,q);
 }
 wrap(5,6,theta);wrap(7,8,0);
 let s='';
 for(let x=0;x<5;x++)for(let y=x+1;y<5;y++){
  const p=pent.has([x,y].join(','))?5:7,q=p+1,C=[x,y,p,q];
  const forward=C.every((v,i)=>A[v][C[(i+1)%4]]);
  const reverse=C.every((v,i)=>A[C[(i+1)%4]][v]);
  s+=forward||reverse?'1':'0';
 }
 if(results.has(s))throw Error('collision');
 results.add(s);
}
console.log(results.size);

```
