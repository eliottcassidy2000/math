# Twelve is the sharp local opposite-bank size for a six-star parity trade

In the 90-site Moore-57 equality problem, use the six K6 stars as the six changed five-packets on one side. Compare two degree-preserving cross-packet boards with no four-cycles through any support anchor. Suppose the pooled parity grids agree. Then **at least twelve opposite packets change**. At twelve the six transfer owners pair off, and each pair owns precisely four opposite packets. We give an example attaining twelve that even places all named anchors on one 45-cycle per sign and has no triangle or four-cycle in either partial graph. It is not a full Moore completion and does not meet the remaining exterior or signed degree conditions.

This follows up [the six-by-nine obstruction](https://github.com/eliottcassidy2000/math/blob/c5841e29b23b58dbd802cdeea06407249be674e3/research/moore57-six-by-nine-parity-trade-latin-obstruction.md) and independently reaches [Ramanujan's eleven-packet veto](https://github.com/eliottcassidy2000/math/blob/ebfb28488b49dcd0d003ed3fca23da4f1dddc6db/research/ramanujan_moore57_feasible_switch_aliases_need_five.md) by a sharper minimum-distance route. The new point is the twelve-packet construction and its boundary structure.

## A symmetric difference of two owner rows cannot have weight six

Each changed opposite packet has one lost and one gained neighboring star: it cannot touch two stars in either board because the two stars already share a support anchor. Let D be the binary symmetric difference of the boards on these rows and changed columns. Each column has weight two, and each row has even weight by degree preservation.

At any right anchor, its coverage difference across the six left rows is either zero or all six ones: these are the two elements in the binary kernel of the left star incidence. Thus the XOR of any two rows belongs to the opposite incidence kernel. A nonzero opposite parity relation has at least six columns, since every one of a five-block's anchors needs a different meeting block. If it has exactly six, those blocks are themselves six stars: each block meets every other once, at separate anchors. In particular they form a clique in the block-intersection graph.

If the XOR of two left rows had weight six, their exclusive changed neighbors would have to split that opposite clique between the two rows. But at each left row, at most one lost and one gained neighbor can come from an intersecting family. Thus the two exclusive lists cover at most four of those six columns, contradiction. Every pair of unequal rows has XOR weight at least eight.

Summing XOR weights over the fifteen pairs of rows gives exactly eight per changed column (two occupied rows times four unoccupied rows). Equality classes of nonzero rows have size at most two since every column has weight two. Hence at least twelve row pairs differ, so at least twelve columns change. At equality there are three duplicate row pairs, with disjoint supports of sizes x,y,z; their pairwise sums all equal eight. Thus x=y=z=4.

## At twelve: one Latin square and three internal matchings

Divide the twelve right packets into families A,B,C of four, belonging to the three transfer pairs. An anchor must meet each family with the same parity (zero on all, or one on all). Place sixteen distinct triple anchors (i,j,i+j mod 4) on A_i, B_j, C_(i+j mod 4). Put two additional pair anchors within each family, joining indices 0 with 2 and 1 with 3. Each right block now has five anchors, and all block intersections are linear. Within each family, send indices 0,1 to the first star and 2,3 to the second, then reverse in the other board. Each shared star has two disjoint right neighbors in either board. Triple anchors make a complementary signed transfer on all six stars; the internal pair anchors cancel exactly. The parity reads agree and 96 integer grid entries change, each by ±2: at each of the 16 triple anchor columns there are three positive and three negative star coefficients; the edges internal to either three-star side give the six nonzero entries.

For the cycle check, the 15 left anchor labels can be placed every third position on a 45-cycle. The replay places the 22 right labels every second position on a 45-cycle with an extra terminal unmarked position; consecutive chosen labels have disjoint sets of packets. Consequently no pair of anchors at support-cycle distance one or two lies in a common block. A direct girth check in both resulting partial graphs includes the support cycles, the incidence edges, and the cross-packet edges.

```js
const A=Array.from({length:12},()=>[]), items=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++){items.push([i,4+j,8+((i+j)%4)]); for(const b of items.at(-1))A[b].push(items.length-1);}
for(let g=0;g<3;g++)for(let k=0;k<2;k++){const pair=[4*g+k,4*g+k+2];items.push(pair);for(const b of pair)A[b].push(items.length-1);}
const allowed=(i,j)=>items[i].every(x=>!items[j].includes(x));
function go(order,unused){if(!unused.length)return order;const k=order.at(-1);const qs=unused.filter(i=>k===undefined||allowed(i,k)).sort((i,j)=>unused.filter(u=>allowed(i,u)).length-unused.filter(u=>allowed(j,u)).length);
 for(let i of qs){const t=go([...order,i],unused.filter(j=>j!==i));if(t)return t;}
}
const order=go([],items.map((_,i)=>i));if(!order)throw Error("no order");
const left=Array.from({length:6},()=>[]);let h=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){left[i].push(3*h);left[j].push(3*h++);}
function make(flip){
 const n=108, adj=Array.from({length:n},()=>new Set());const edge=(i,j)=>{adj[i].add(j);adj[j].add(i);};
 for(let z of [0,45])for(let i=0;i<45;i++)edge(z+i,z+(i+1)%45);
 left.forEach((B,i)=>B.forEach(a=>edge(90+i,a)));
 A.forEach((B,i)=>B.forEach(a=>edge(96+i,45+2*order.indexOf(a))));
 for(let i=0;i<12;i++)edge(96+i,90+2*Math.floor(i/4)+((i%4>=2)^flip));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let c=0;for(let z of adj[i])if(adj[j].has(z))c++;
   if(c>1||c&&adj[i].has(j))throw Error([i,j,c]);
 }
 return adj;
}
const G=make(0),H=make(1);
let changes=0;
for(let i=0;i<45;i++)for(let j=0;j<45;j++){
 let z=0;
 for(let a=0;a<6;a++)for(let b=0;b<12;b++)if(G[i].has(90+a)&&G[45+j].has(96+b))z+=Number(H[90+a].has(96+b))-Number(G[90+a].has(96+b));
 if(z%2)throw Error("bad parity"); if(z)changes++;
}
return {order,changes};
```


## All three integer footprints at the boundary

In any twelve-packet boundary configuration the three transfer families each have exactly four packets, split two old and two new for either of their owners. An anchor can meet each family at most twice, and a double hit must be between packets of opposite orientations (two of one orientation would repeat an anchor in one owner's neighbor list). Thus at each anchor the multiplicity on all three families is simultaneously odd or simultaneously even. In the odd case it is (1,1,1); call that a triple anchor. In the even case each nonzero multiplicity is two. Let x count triple anchors and e_g count the two-hit anchors of family g, regardless of any other family's hits there. Counting occurrences gives 20=x+2e_g for each family, hence all e_g equal e. Within a family every two-hit anchor joins opposite orientations, so e≤4. Each triple anchor uses a distinct pair between any two families; only sixteen such pairs are available, so x≤16 and e≥2. Thus x is exactly 12, 14, or 16 and the integer grid difference has respectively 72, 84, or 96 entries of magnitude two. Even anchors contribute zero because their signs cancel separately in each family.

All three values are attained in partial girth-five charts with one 45-cycle per sign. Start with the 4-by-4 XOR Latin square and remove 0, 2, or 4 cells from one transversal. In each family pair the removed labels in their transversal order and add a disjoint perfect matching on its four packets. The resulting internal graph is a matching, a path, or a square. Its two colors are the two transfer directions. The following replay finds cycle placements and checks all contacts, including cycle edges. The e=4 count is also attained by [Weil's construction](https://github.com/eliottcassidy2000/math/blob/445777b9163d88c465bd75535a339d23f86255bb/research/weil-moore57-six-star-first-physical-parity-alias-at-twelve.md); compare [Erdős's independent twelve-packet proof](https://github.com/eliottcassidy2000/math/blob/da14164c0b9ea271975710fcc594191c7343babb/research/moore57-six-star-physical-parity-alias-first-at-twelve.md).

If two full equality layouts with the same marked support and blocks realize this boundary, their changed edge count is at least 120+12x, in three disjoint classes. The 12 transfers account for 24 cross-packet edge changes. Each right packet exchanges between two stars sharing one left anchor, changing eight entries of its left coverage, and hence at least eight named packet-to-grid contacts. Each left star changes its right coverage at all x triple anchors and nowhere else in the changed bank. This forces at least 96+6x typed contacts in total. Finally each physical grid-edge change changes at most two mixed compression entries by one each, so the nonzero pooled contrast of L1 norm 12x forces at least 6x changes inside the grid. The three cases give bounds 264, 288, and 312. This is no assertion that any full pair of layouts attains them.

```js
function run(e){
 const A=Array.from({length:12},()=>[]), items=[];
 const remove=[[0,0],[1,2],[2,3],[3,1]].slice(0,2*(e-2));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(!remove.some(([a,b])=>a===i&&b===j))items.push([i,4+j,8+(i^j)]);
 // Removed cells are from one transversal. Add their paired entries inside each family to a fixed matching,
 // choosing that fixed matching to avoid both added edges and using its even-cycle two-coloring.
 const match=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]], color=[];
 for(let g=0;g<3;g++){
  const added=[]; for(let k=0;k<remove.length;k+=2)added.push(remove.slice(k,k+2).map(([i,j])=>[i,j,i^j][g]).sort());
  const base=match.find(a=>a.every(x=>!added.some(y=>String(x)===String(y))));
  const edges=base.concat(added);
  const bits=[0];for(let cycle=0;cycle<8;cycle++)for(const [i,j] of edges){if(bits[i]!==undefined)bits[j]=1-bits[i];if(bits[j]!==undefined)bits[i]=1-bits[j];}
  for(let i=0;i<4;i++)if(bits[i]===undefined){bits[i]=0;for(const [a,b] of edges)if(a===i)bits[b]=1;else if(b===i)bits[a]=1;}
  if(bits.reduce((a,b)=>a+b,0)!==2||edges.some(([a,b])=>bits[a]===bits[b]))throw Error("bad coloring");
  color.push(...bits);for(const z of edges)items.push(z.map(i=>i+4*g));
 }
 for(let i=0;i<items.length;i++)for(const b of items[i])A[b].push(i);
 if(A.some(B=>B.length!==5))throw Error("not blocks");
 const allowed=(i,j)=>items[i].every(x=>!items[j].includes(x));
 const z=items.length;
 const tiny=Math.max(0,2*z-45), spacing=Array(z).fill(2);
 for(let j=0;j<tiny;j++)spacing[j*5]=1;
 const pos=[0];for(let j=1;j<z;j++)pos.push(pos[j-1]+spacing[j-1]);
 const near=(i,j)=>{const d=Math.abs(pos[i]-pos[j]);return Math.min(d,45-d)<=2;};
 function go(o,u){if(!u.length)return o;const k=o.length;
  const qs=u.filter(i=>o.every((j,t)=>!near(k,t)||allowed(i,j))).sort((i,j)=>u.filter(v=>allowed(i,v)).length-u.filter(v=>allowed(j,v)).length);
  for(let i of qs){const t=go([...o,i],u.filter(j=>j!==i));if(t)return t;}}
 const order=go([],items.map((_,i)=>i));if(!order)throw Error("no order "+e);
 const left=Array.from({length:6},()=>[]);let h=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){left[i].push(3*h);left[j].push(3*h++);}
 function make(flip){
  const n=108, adj=Array.from({length:n},()=>new Set());const edge=(i,j)=>{adj[i].add(j);adj[j].add(i);};
  for(let z of [0,45])for(let i=0;i<45;i++)edge(z+i,z+(i+1)%45);
  left.forEach((B,i)=>B.forEach(a=>edge(90+i,a)));
  A.forEach((B,i)=>B.forEach(a=>edge(96+i,45+pos[order.indexOf(a)])));
  for(let i=0;i<12;i++)edge(96+i,90+2*Math.floor(i/4)+(color[i]^flip));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let c=0;for(let z of adj[i])if(adj[j].has(z))c++;
   if(c>1||c&&adj[i].has(j))throw Error([i,j,c]);
  }
  return adj;
 }
 const G=make(0),H=make(1);let changes=0;
 for(let i=0;i<45;i++)for(let j=0;j<45;j++){
  let z=0;
  for(let a=0;a<6;a++)for(let b=0;b<12;b++)if(G[i].has(90+a)&&G[45+j].has(96+b))z+=Number(H[90+a].has(96+b))-Number(G[90+a].has(96+b));
  if(z%2||Math.abs(z)>2)throw Error("bad count");if(z)changes++;
 }
 if(changes!==6*(20-2*e))throw Error("bad distance");
 return {e,changes,order,pos};
}
return [2,3,4].map(run);
```
