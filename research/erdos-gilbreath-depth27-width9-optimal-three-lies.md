# Sharp 17 adaptive reads for three lies on nine cells

On the [128 actual-prime parity states at depth 25](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), three wrong reports can be corrected with **17 adaptive reads**, stopping by depth 27 and using only the first nine base cells and the descendants within that window. Both the report budget and base width are sharp with this row limit. [Lagrange's full-bank cut calculation](https://github.com/eliottcassidy2000/math/blob/365187ec35edd1d2918d198e91d4a6ff2503f850/research/lagrange-gilbreath-three-row-exact-physical-width-distance.md) gives distance 5 at width eight and distance 7 at width nine. If two words differ on at most six physical cells, a common answer function can disagree with each in at most three places; that defeats any no-reread adaptive policy. At width nine the complete bank has 24 cells,. The exact fixed budget at this same width is 22.

For 16 binary questions, correct decoding would require disjoint sets of answer transcripts for each seed with up to three errors. Their total is 128(1+16+120+560)=89216 > 65536. This bound holds for arbitrary binary questions, even unphysical ones.

The opening cells (relative depth, column) are (0,6), (1,3), (1,7), (2,0), (2,2), (2,3), (2,4). They form a basis, but only one is from the base row. Translate by the word fitted to the openings after subtracting the known affine reference. This is the same [adaptive pivot principle](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) as the mixed openings for two errors. Here it leaves a ten-read physical tree for four discrepancy layers, checked across every choice of at most three faults. The tree leaves encode minus one minus the residual in opening coordinates.

## Standalone replay

```js
const tree=[7,[18,[1,[23,[5,[11,[0,-1,[8,-1,[9,-1,[15,-1,-9]]]],[10,[3,-1,[13,-1,[14,-1,-3]]],[2,[3,-1,[9,-1,-35]],[0,[4,-1,-75],[4,-21,-8]]]]],[3,[13,-1,[22,[14,-1,[15,-1,-37]],[10,[11,-1,-3],[2,-33,-57]]]],[14,[0,[11,-1,[13,-1,-3]],[2,-1,[9,-2,-6]]],[4,[11,[13,-1,-3],-3],[2,[9,-3,-81],-73]]]]],[0,[15,[11,-1,[2,[3,-1,[5,-1,-3]],[8,-1,-21]]],[22,[4,-1,[13,-1,-20]],[3,[5,[8,-1,-9],-98],[2,-18,-10]]]],[2,[22,[8,-1,[9,-1,[10,-9,-21]]],[15,[5,[8,-1,-9],-45],-9]],[11,[3,[8,-1,[10,-9,-21]],[9,-69,-65]],[13,-21,[4,[5,-21,-49],-67]]]]]],[9,[0,[3,[5,-1,[10,-1,[13,-1,-33]]],[4,[11,-1,[5,[10,-1,-35],-3]],[2,[5,-1,-81],[8,-10,[14,-2,-69]]]]],[23,[5,[2,-1,[3,-1,[13,-2,-38]]],[2,[3,-1,-2],[14,-2,[22,-2,-69]]]],[4,[2,[3,[8,-1,-13],-15],[3,-17,[13,-69,-19]]],[14,[5,-97,[22,-2,-69]],-69]]]],[5,[3,[10,[0,[2,-1,[11,-1,-25]],[8,-1,-9]],[11,[14,[15,-1,-5],[13,-66,-33]],[0,-35,-21]]],[4,[10,[11,-1,-35],-35],[2,[13,[14,-35,-81],-50],[13,-10,-105]]]],[4,[3,[10,[13,-1,-33],-33],[11,[2,-33,[13,-10,-27]],[13,[14,-35,-81],[14,-68,-7]]]],[2,[11,[3,-33,[10,-10,-81]],-81],[0,[10,-10,[11,-10,-81]],[8,-10,[14,-2,-69]]]]]]]],[10,[5,[1,[11,[22,-1,[0,[3,-1,[13,-1,-3]],[8,-1,-9]]],[3,[2,[13,-1,[14,-1,-3]],[0,[9,-1,-25],-17]],[4,[13,[14,-1,-3],-3],[13,-18,[14,-113,-3]]]]],[2,[9,[0,[3,-1,[11,-1,-3]],[8,-1,[11,-13,-17]]],[14,[11,[15,-1,-5],-25],[13,-66,-33]]],[0,[9,[8,[11,-1,-25],-17],[4,-25,[13,-25,-12]]],[4,[8,[9,-17,-25],-17],[13,-17,[14,-71,-4]]]]]],[13,[4,[3,[1,[11,-1,[14,-1,-3]],[2,[9,-1,-33],[0,-25,-17]]],[14,[11,-1,[15,-3,-18]],-3]],[2,[15,[3,-1,[14,-18,-3]],-18],[0,[1,[11,-73,-18],-10],[1,[14,-6,-65],[14,-2,-69]]]]],[3,[1,[11,[9,[14,-1,-3],-33],-3],[9,[0,[11,-33,-3],-53],-33]],[9,[4,-3,[14,[15,-3,-18],-3]],[0,[1,-3,[11,-33,-3]],[8,-3,-11]]]]]],[22,[23,[9,[5,[0,-1,[1,-1,-13]],[3,[1,-1,-33],[2,-3,-73]]],[13,[15,[11,[1,-1,-33],[2,-35,-25]],[0,[14,-5,-66],[14,-6,-65]]],[4,-33,[5,-83,-33]]]],[1,[3,[0,[9,-1,-66],[2,-13,[4,-21,-65]]],[5,[0,-42,[13,-65,-101]],-65]],[0,[15,[5,[8,-66,-13],-33],-66],[5,[8,[9,-13,-66],-13],[2,[13,-13,-41],-65]]]]],[1,[2,[3,[5,[9,-1,[13,-5,-33]],[9,[11,-33,-3],-33]],[4,[9,-3,[11,-33,-3]],[11,[0,-73,-6],[13,-18,-3]]]],[0,[4,[3,-33,[11,-73,-3]],[8,-73,[9,-73,-6]]],[15,[13,[8,-73,-6],[4,-23,-34]],[14,-6,[23,-6,-65]]]]],[5,[14,[0,[13,-5,[15,-33,-5]],[2,[8,-5,-13],-17]],[13,[15,-33,[23,-5,-66]],-33]],[3,[13,[14,[15,-33,-5],-33],-33],[4,[9,[11,-33,-3],-33],[2,[11,-33,-81],[0,-73,-6]]]]]]]]],[1,[2,[0,[22,[5,[15,-1,[9,[13,-1,[14,-1,-37]],[8,[10,-1,-5],-9]]],[3,[13,[14,-1,[15,-1,-37]],[14,[15,-1,-37],-37]],[9,[11,[13,-1,-37],[4,-3,-85]],[4,[8,-7,-11],-65]]]],[15,[14,[9,[3,-1,[5,-1,-3]],[8,[10,-1,-5],-9]],[3,[5,[23,-1,-70],[9,-3,-33]],-3]],[9,[5,[18,[8,-1,-9],[3,-5,-39]],[3,-37,[4,-3,-18]]],[8,[10,[18,-9,-5],-5],[10,-9,[18,-9,-5]]]]]],[18,[22,[5,[8,[9,-1,[15,-1,-9]],[9,[15,-1,-9],-9]],[3,[8,[13,-1,-37],[10,-9,-49]],[4,-11,[9,-2,-65]]]],[4,[8,[9,[15,-1,-9],-9],-9],[10,-9,[11,-9,-67]]]],[3,[22,[5,[8,-1,-9],[4,[9,-41,-11],-65]],[8,[10,-9,-5],[9,[11,-9,-17],-9]]],[4,[11,[5,-9,[10,-11,-65]],[8,[9,-3,-11],-11]],[10,[11,-65,[13,-26,-11]],[5,[13,-65,-34],-65]]]]]],[3,[11,[10,[23,[0,[5,-1,[13,-1,-37]],[4,[8,-1,-9],-2]],[9,[0,-1,[18,-9,-17]],[4,-9,[5,-9,-65]]]],[4,[0,[9,-1,-5],[5,-9,[13,-65,-49]]],[5,[13,-65,[14,-67,-34]],-65]]],[13,[9,[0,[8,[10,-1,-29],-17],-17],[22,[4,[5,-21,-49],[14,-36,-65]],[10,[18,-9,-17],[4,-82,-67]]]],[4,[5,[9,-17,[14,-67,-49]],-49],[14,-67,[5,[9,-4,-67],-49]]]]],[15,[9,[0,[4,[5,-1,-3],[8,[14,-14,-73],-2]],[10,-2,[5,-34,[14,-2,-65]]]],[5,[13,[22,-65,-34],-34],[23,[10,-2,[13,-65,-34]],-65]]],[14,[5,[4,[9,-17,[10,-9,-51]],[9,-97,[11,-65,-67]]],[23,[9,-2,[22,-65,-6]],-65]],[4,[10,[9,-19,[11,-65,-11]],[11,-65,[13,-65,-49]]],[5,[13,-65,[22,-65,-34]],-65]]]]]],[2,[0,[5,[22,[15,[9,-1,[3,[10,-1,-5],-35]],[14,[9,[10,-1,-5],-5],[3,[23,-5,-66],-7]]],[10,[8,[9,[15,-1,-5],-5],[9,-17,[18,-9,-5]]],[13,-5,[14,-5,[15,-33,-5]]]]],[15,[3,[13,[9,-1,[14,-5,-33]],-33],[4,[9,-3,[11,-33,-7]],[8,[14,-22,-81],-2]]],[18,[3,[9,-37,[11,-5,-7]],-7],[13,-5,[22,[3,-41,-7],[14,-5,-33]]]]]],[10,[18,[3,[9,[15,[4,-1,-2],[11,-9,-17]],-9],[4,[5,-9,[13,-2,-19]],[5,[13,-2,-97],-2]]],[11,[5,[8,-5,[9,-17,-9]],[3,-41,-2]],[13,-17,[3,[4,-17,-4],-11]]]],[5,[9,[11,[14,[8,-5,-13],[13,-74,-41]],[3,-17,-43]],[8,-5,[18,-9,-5]]],[3,[8,[9,-41,[13,-5,-33]],-41],[4,[8,-7,-41],[9,[11,-2,-89],-65]]]]]],[18,[22,[4,[13,[3,[0,-1,[5,-17,-2]],[14,-2,[15,-2,-19]]],[9,[14,[15,-2,-19],-19],[0,-7,[3,-49,-19]]]],[14,[5,[13,-2,[15,-2,-97]],-2],[9,[13,-2,[15,-2,-19]],[0,-77,[10,-2,-65]]]]],[3,[4,[9,-17,[0,-5,[11,-9,-17]]],[11,[5,-97,-2],[9,[13,-17,-4],-67]]],[5,[13,[4,-17,[15,-2,-97]],-97],[15,[14,-2,[23,-2,-69]],[13,[0,-10,-2],[4,-19,-97]]]]]],[4,[11,[5,[0,[8,-5,[9,-17,-5]],[8,[9,-17,-5],-17]],[3,[0,[13,-5,-33],[10,-17,-41]],[9,[13,-2,-19],-65]]],[23,[0,[8,[10,-25,-5],-17],[13,-17,[14,-17,-4]]],-17]],[3,[14,[11,[0,-5,[5,-17,-2]],[13,-17,[15,-4,-17]]],[5,[13,[15,-4,-17],-4],[9,[13,-99,-4],-65]]],[14,[5,[11,[13,-2,-97],-17],[9,-2,[10,-2,-65]]],[5,[9,-4,[13,-65,-34]],[9,[10,-2,-65],-65]]]]]]]]];
const base=[6,12,16,17,19,20,21];
const width=9, budget=17;
let row=Array.from({length:width},(_,i)=>[1,2,4,8,16,32,64,127][i%8]), cells=[];
for(let d=0;d<3;d++){cells.push(...row);row=row.slice(1).map((x,j)=>x^row[j])}
const bit=x=>x.toString(2).replace(/0/g,"").length%2;
const encode=x=>base.reduce((s,j,k)=>s|(bit(x&cells[j])<<k),0);
const inv=[];
for(let x=0;x<128;x++){
  let k=encode(x);
  if(inv[k]!==undefined)throw Error("dependent opening");
  inv[k]=x;
}
const faults=[0];
for(let i=0;i<budget;i++){
  faults.push(1<<i);
  for(let j=0;j<i;j++){
    faults.push((1<<i)|(1<<j));
    for(let k=0;k<j;k++)faults.push((1<<i)|(1<<j)|(1<<k));
  }
}
let checked=0,worst=0;
for(let w=0;w<128;w++)for(const F of faults){
  const residual=w^inv[encode(w)^(F&127)], used=new Set(base);
  let n=tree,q=7;
  while(Array.isArray(n)){
    const [j,left,right]=n;
    if(q>=budget||used.has(j)||j<0||j>=cells.length)throw Error("illegal read");
    used.add(j);
    n=(bit(residual&cells[j])^((F>>q++)&1))?right:left;
  }
  if(-1-n!==encode(residual))throw Error("wrong seed");
  checked++;worst=Math.max(worst,q);
}
if(checked!==106752||worst!==17)throw Error("unexpected totals");
console.log({checked,worst});

```

This is finite parity recovery, not a bound on integer heights or a proof of Gilbreath's conjecture.

## Exact fixed comparison at width nine: 22 reads

The union of the four weight-seven difference words contains 21 of the 24 cells. Thus only cells 0, 4 and 8 (all base-row cells) can be removed. Removing both 0 and 8 reduces a difference word to weight six; either pair {0,4} or {4,8} can be dropped without reducing minimum distance below seven. This yields exactly two optimal fixed banks, each of size 22. To replay this after the code above:

```js
const words=Array.from({length:127},(_,i)=>cells.map(x=>bit(x&(i+1))));
const mass=v=>v.reduce((s,x)=>s+x,0);
const w7=words.filter(w=>mass(w)===7);
const optional=cells.flatMap((_,i)=>w7.some(w=>w[i])?[]:[i]);
if(w7.length!==4||optional.join()!=="0,4,8")throw Error("weight-seven support");
const valid=drop=>words.every(w=>mass(w)-drop.reduce((s,i)=>s+w[i],0)>=7);
if(valid([0,8])||!valid([0,4])||!valid([4,8]))throw Error("fixed optimum");
```
