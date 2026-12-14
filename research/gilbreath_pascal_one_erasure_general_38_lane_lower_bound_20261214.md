# Even a non-meet-closed 37-lane layout cannot protect 35 on nine bits

The [meet-closed obstruction](https://github.com/eliottcassidy2000/math/blob/83fb4d916caea67d671eb29d672bee1a94bef5a2/research/gilbreath_pascal_meet_closed_one_erasure_two_short_rigidity_20261214.md) leaves open a general 37-lane layout protecting 35 after one loss. In the free-input Pascal model on nine address bits, it is impossible without **any** meet-closure assumption or assumption on the observed bits. Thus at least 38 whole lanes are needed for a fixed one-erasure layout. This is not a claim that 38 suffice.

More generally suppose k lanes on an n-bit Boolean cube certify k−2 paid cells after any one erased lane. The layout is fixed before the erasure. Use the k columns indexed by the queried set Q as a basis: the restricted Pascal matrix is unitriangular, even without meet closure. Let x be the basis completion of the measured syndrome, D its zero coordinates, d=|D|≤2. Let w_i be the inverse-zeta column for flipping the input indexed by i. This vector is supported at and above i, contains i and all its upper covers, and, when i has exactly one upper cover j, is exactly e_i+e_j. The last assertion holds because every strict upper element lies above j, so the two direct zeta columns sum to e_i.

After erasing lane i, x+w_i is a legal completion (addition over F₂). The robust floor implies

    |w_i|−2|w_i∩D| ≤ 2−d.

For any physical output column c in these basis coordinates, using that column plus the basis representation of x+c gives a completion of cost at most 1+|x+c|. Use the physical column at address 0. Its syndrome is all ones; its basis representation contains every minimal element of Q, since a minimal element has only itself in its zeta row. The un-erased floor implies |c|−2|c∩D|≤3−d, so there are at most 3+d minimal elements. This argument still works if address 0 is itself a basis column.

**d=0.** Every i has at most one upper cover. Every vertex lies on an upward chain from some minimal element, and there are at most three such chains, each of size at most n+1. Thus k≤3(n+1).

**d=1.** Let the unique defect be B. Each nonmaximal vertex other than B has an inverse column hitting B, of weight at most three. With one cover its cover must be B. With two covers B must be one of them, and the other cover is maximal: it is incomparable with B, while all nonmaximal vertices other than B lie strictly below B. Hence the vertices strictly below B are all minimal. Let their number be t. There are at most four minimal vertices. The at most two covers of B are maximal, since |w_B|≤3. The other maximal vertices not above B can only be isolated, or a second cover of one of those t vertices. Counting gives at most 11 vertices in total (this bound is not intended to be sharp).

**d=2.** All maximal vertices are defects, since a nondefective maximal vertex would have w_i=e_i, which loses one beyond the allowed slack. Every nondefect has a defect as an upper cover: if its inverse column hits just one defect, it has weight at most two, hence that defect is its unique cover. If it hits both, the weight is at most four; with two or more covers at least one cover must be a defect, or the support would already have at least five entries. Thus there are at most two nondefective covers at any nondefect. If both defects are maximal, no nondefective chain can have three vertices x<y<z: the maximal cover of x cannot lie above y, so y has the other maximal defect as cover, which z would obstruct. If there is one maximal defect A and one nonmaximal defect B, each nondefect below B is covered by B and these form an antichain; the other nondefects are coatoms of A, again an antichain. In either case a nonminimal nondefect is an upper cover of a minimal nondefect or of the nonmaximal defect B. The former contributes at most two for each minimal nondefect; the latter contributes at most three (|w_B|≤4). There are at most five minima, giving k≤5+10+3+2=20.

For n=9 these bounds are 30, 11 and 20, all below 37. A layout with fewer reads cannot replace a missing 37-lane layout: supplement it arbitrarily to 37, and any loss of one read leaves all but at most one of the original reads intact. This settles the stronger lower bound for the nine-bit calibrated problem. It does not use the arithmetic of the prime 84,047, constrain adaptive replacement protocols, or settle whether a 38-lane protected read is possible.

The replay enumerates all query sets and syndromes on cubes through dimension three as a finite check independent of the proof.

```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function verify(n){
 const m=1<<n,max=[0,0,0],witness=[null,null,null];let tests=0;
 for(let read=0;read<1<<m;read++){
  const Q=Array.from({length:m},(_,i)=>i).filter(i=>read&(1<<i)),k=Q.length;
  const C=Array.from({length:m},(_,u)=>Q.reduce((s,q,i)=>s|(((u&q)===u?1:0)<<i),0));
  const min=new Int16Array(1<<k).fill(m+1);
  for(let y=0;y<1<<m;y++){
   let z=0;for(let i=0;i<m;i++)if(y&(1<<i))z^=C[i];min[z]=Math.min(min[z],pc(y));
  }
  for(let x=0;x<1<<k;x++){
   let b=0;for(let j=0;j<k;j++)if(x&(1<<j))b^=C[Q[j]];
   const loss=k-pc(x);if(loss>2)continue;tests++;
   if(min[b]<k-2||Q.some((_,i)=>min[b^(1<<i)]<k-2))continue;
   if(k>max[loss]){max[loss]=k;witness[loss]={Q,x};}
   if(k>[3*(n+1),11,20][loss])throw Error("violated");
  }
 }
 return {n,tests,max,witness};
}
for(let n=1;n<=3;n++)console.log(verify(n));
```
