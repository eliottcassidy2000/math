# Exact CRT spacing for the four last two-hot triangles

The [four extremal depth-37 two-hot words](https://github.com/eliottcassidy2000/abstract-structures/blob/c6b42c246733cae4083a4d662e12aae7da6ad54c/abstract-concepts/gilbreath-marked-prime-comparisons/two-hot-extremal-disjointness.md) cannot overlap in a gap. Their starts satisfy a much stronger arithmetic separation. On any tape of increasing odd sites passing every prime in the wheel through 37, two occurrences of these templates must start at least **129,159,026** physical units apart. This is sharp for that finite wheel. The same spacing is a necessary bound for actual consecutive-prime occurrences all above 37; attaining it with actual consecutive primes is conditional on Dickson. It does not separate other nonbinary cones or constrain the prime-3 apex.

The full wheel gives an exact packing density as well: at most **780** starts per physical period of length **7,420,738,134,810**, with the bound attained by a periodic odd-site tape passing the wheel. This is an upper bound in integer position, not a statement about density by prime index. The optimizing tape may have large connecting gaps; only the four marked windows obey their local two-hot caps.

## Compress the wheel before searching for a gap

Call the four words A,B,C,D in the order below. For each prime p choose its omitted residue in the whole tape; CRT permits a single translation in half-coordinates so all the omitted residues are zero. The half-coordinates are integer positions since the sites are odd; physical differences are twice half-coordinate differences. In this normalization the seven primes 3,5,7,11,13,17,23 leave a **unique** start class for each word. Their product is P=5,870,865, and the class labels are
```
r_A=3430873, r_B=3430871, r_C=r_D=2439884  mod P.
```
Write a start as r_i+kP. The other primes through 37 give these allowed classes of k:
```
          A                  B                  C                  D
19   0,8                0,8                10,18              10,18
29   10,23,28           10,21,23,28        0,5,18             0,5,7,18
31   4,5,15,24,27       4,5,15,24,27       3,6,15,25,26       3,6,15,25,26
37   2,3,7,10,14,21,28,30,33   2,3,7,10,14,21,26,30,33
     3,6,8,15,22,26,29,33,34   3,6,10,15,22,26,29,33,34   (C,D respectively)
```
An A/B occurrence and a C/D occurrence cannot share k because their mod-19 classes are disjoint. C and D have the same start, so at most one can occur. B and A start two half-units apart if they share k, but B's first half-gap is 3, so A would request an interior site of that gap. Hence there is at most one marked window per k.

For separation, compare starts in blocks k and k+h. The conjunction is feasible exactly when all four primes p permit a local pair of residues of k differing by h; CRT combines those four witnesses independently. Testing h=0,…,11 gives the first legal distance at h=11, **A to B**, of 64,579,513 half-units. Any h≥12 is too large since the class labels span only 990,989 half-units. The two windows of the winning pair also leave an omitted residue mod each of 41,43,47,53,59,61,67,71,73; primes greater than 78 cannot be covered by only 78 sites. Thus the attaining pair is admissible as a two-window pattern even without a wheel limit. For Dickson's conditional transfer, force every non-site inside either prescribed window composite by a fresh auxiliary prime larger than the pair's span, choose the CRT progression separately from the avoidance tests, then apply the admissible linear-forms conjecture. It is unnecessary to force the entire interval between the windows to have no primes.

For the packing count, one k-period has length 19·29·31·37. The four words individually allow 270,360,270,360 k-classes. The A/B overlap has 240, and C/D also 240, by products of the intersection sizes. Cross-group intersections vanish. Therefore 780 k-classes permit one occurrence. Select one per allowed class and periodically concatenate their site lists. The separation proof makes their windows disjoint with ample space; all selected sites avoid the same omitted residue at every wheel prime. Their connecting gaps do not change the template windows. This attains 780 per period in the fixed-wheel model.

## Short arithmetic replay

```js
const w=["01013212232221202108701231012322212312",
"21013212232221202108701231012322212312",
"21321222321013210780120212223221231010",
"21321222321013210780120212223221231012"];
const off=w.map(a=>{let o=[0];for(const g of a)o.push(o.at(-1)+ +g+1);return o});
const core=[3,5,7,11,13,17,23], ext=[19,29,31,37];
const allowed=(o,p)=>Array.from({length:p},(_,s)=>s)
 .filter(s=>o.every(a=>(s+a)%p!==0));
const rs=off.map(o=>{let r=0,P=1;for(const p of core){
 const u=allowed(o,p);if(u.length!==1)throw Error("multiple classes");
 while(r%p!==u[0])r+=P;P*=p;
}return r;});
const P=core.reduce((a,b)=>a*b,1);
const bank=ext.map(p=>off.map((o,i)=>Array.from({length:p},(_,k)=>k)
 .filter(k=>o.every(v=>(rs[i]+P*k+v)%p!==0))));
const cnt=i=>bank.reduce((v,a)=>v*a[i].length,1);
const same=(i,j)=>bank.reduce((v,a)=>v*a[i].filter(k=>a[j].includes(k)).length,1);
let best=[Infinity];
for(let h=0;h<=11;h++)for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 const span=h*P+rs[j]-rs[i];
 if(span<=0||(h===0&&i===1&&j===0))continue; // B's first gap hides A
 if(span<best[0]&&bank.every((a,k)=>a[i].some(s=>a[j].includes((s+h)%ext[k]))))
  best=[span,i,j,h];
}
if(rs.join()!=="3430873,3430871,2439884,2439884"||
 best.join()!=="64579513,0,1,11")throw Error("spacing");
if(cnt(0)+cnt(1)-same(0,1)+cnt(2)+cnt(3)-same(2,3)!==780)throw Error("density");
const both=[...off[0],...off[1].map(v=>v+best[0])];
for(const p of [41,43,47,53,59,61,67,71,73])
 if(allowed(both,p).length===0)throw Error("inadmissible");
```

## The connecting gaps cannot remain under cap 9

This finite-wheel density construction expressly allows long spacers. If the **whole** strip instead has normalized cap 9, every half-step is at most 10. Just the wheel through 13 then disconnects the half-coordinate line. Modulo 15,015 the consecutive unit gaps greater than 10 are exactly (2777,2788) and (12227,12238), both of length 11. Thus the largest connected component has half-coordinate span 9,439, and the other type has span 5,554. This is exact for the wheel through 13 alone, by taking every available site in the longer component. Skipping available sites cannot bridge a gap of length 11. A cap-nine strip passing the larger wheel therefore has physical span at most 18,878, so in particular it cannot contain two of the marked extremal triangles. This is a physical boundary obstruction, not a new cap for actual primes or a claim about which triangles approach the boundary.

The short replay is to scan integers 1 through 15,016, retain those coprime to 15,015, and record adjacent differences exceeding 10. Translation of the common forbidden classes by CRT does not change either maximum span. The [cap-six five-hot result](https://github.com/eliottcassidy2000/math/commit/141def889f9696286430b150edb0e92e27db577d) also uses disconnected wheel geometry, for a different template family.

## Exact two-sided boundary around a template on the wheel through 37

Retaining the complete 270,360,270,360 start classes gives much smaller *local* cap-nine components. In half-coordinates the maxima for each template are:

| Template | before template start | after template end | total component span |
|---|---:|---:|---:|
| A | 675 | 361 | 976 |
| B | 673 | 361 | 976 |
| C | 361 | 675 | 976 |
| D | 361 | 673 | 976 |

The side maxima need not occur in the same class. The total physical span of a globally cap-nine strip containing one of these words is therefore at most **1,952** on the wheel through 37. Every row of the table is attained as a wheel component, by filling all allowed sites outside the chosen template within that component while leaving its gaps unchanged. This strengthens only the cap-nine strips **that contain a template**, not the global component bound without that hypothesis. The [parallel one-sided barrier result](https://github.com/eliottcassidy2000/math/commit/2c560187d2fa10fdd97791eb9a6bc31e1e8e29be) forces a large prime gap ahead using fewer wheel factors. The table provides exact simultaneous component sizes in the larger wheel and bounds in both directions.

For replay following the code above, generate k by CRT from each template's columns of `bank`. Starting at the start or last half-coordinate, keep walking to the next allowed coordinate in the indicated direction; stop if none of the next ten are allowed. Any other cap-nine walk stays within these components.

```js
function lifts(i){
 let roots=[0],m=1;
 for(let j=0;j<ext.length;j++){
  const q=ext[j],r=[];
  for(const u of roots)for(let v=0;v<q;v++)
   if(bank[j][i].includes((u+v*m)%q))r.push(u+v*m);
  roots=r;m*=q;
 }
 return roots;
}
const wheel=[...core,...ext], legal=x=>wheel.every(p=>x%p!==0);
function boundary(x,sgn){
 while(true){
  let d=1;while(d<=10&&!legal(x+sgn*d))d++;
  if(d>10)return x;
  x+=sgn*d;
 }
}
const m=rs.map((r,i)=>{
 const maxima=[0,0,0];
 for(const k of lifts(i)){
  const s=r+k*P,t=s+off[i].at(-1),l=boundary(s,-1),u=boundary(t,1);
  [s-l,u-t,u-l].forEach((v,j)=>maxima[j]=Math.max(maxima[j],v));
 }
 return maxima;
});
if(JSON.stringify(m)!=="[[675,361,976],[673,361,976],[361,675,976],[361,673,976]]")
 throw Error("boundary table");
```

## A forty-unit gap is unavoidable in the intervening spacer

Use the whole wheel through 37 on the two templates, and use only the wheel through 23 to lower-bound the connecting gaps. In half-coordinates the latter wheel has period 111,546,435 and largest eligible-site gap 20. There are 12 gaps of size 20 per period, and the largest cyclic separation between their left endpoints is 20,332,491. The true distance from one template's last site to the next template's first site is at least 64,579,513−110 in half-coordinates. Hence every such spacer contains an entire length-20 wheel hole. The actual tape must jump it, so it has a physical gap of at least **40**. This applies to consecutive-prime occurrences above 37 and to any residue-compatible tape under these hypotheses. It is not an exact spacer cap when the filler must satisfy all tests through 37; 20 is only sufficient if the filler is permitted to use every site of the coarser wheel through 23.

The gap census can be done without storing the large wheel. Form the ordered list of the 92,160 classes modulo 255,255 coprime to 3,5,7,11,13,17. Translate it by k·255,255 for k=0,…,436, discard multiples of 19 or 23, and keep the previous eligible site. The wrap gap is 2. Record left endpoints of gaps ≥20; the first and last are 6,928,322 and 104,618,093, and their cyclic gap maximum is as stated. No gap exceeds 20.
