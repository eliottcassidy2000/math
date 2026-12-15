# A rooted matching bijection for the 6,300 optimal observer banks

The independent [optimal remainder census](https://github.com/eliottcassidy2000/math/blob/9c49a3a62d623f23ff90b53eaa8dc92e6fec9aef/research/hoffman-singleton-optimal-observation-6300-pentagon-stars.md) identifies the shape as five disjoint pentagons joined by bridges to one hub. There is a compact address for each optimal bank, not just agreement of two counts:

1. Choose the hub r (50 choices).
2. Choose the two omitted branch centers U,V among its seven neighbors (21 choices).
3. Choose the one omitted edge of the six-edge perfect matching between the U and V leaf groups (six choices).

The exact local replay below proves existence and uniqueness for each of those 50·21·6 addresses. In a fixed chart, naming the pentagon at **any single retained center** also determines the entire bank: pair compatibility between any two retained centers is a permutation of six options, and those permutations agree around all triples.

## Why only six options per center

The hub is intrinsic (the unique degree-five vertex in the surviving shape). The radius-two chart partitions its other vertices into seven centers and their six-leaf sets. Each pentagon uses one retained center and two of that center's leaves next to it. The two remaining pentagon vertices are adjacent. They cannot belong to that center's own leaf set, by the absence of triangles; nor to the leaf sets of any other retained center, since that would give an extra edge between distinct pentagons. Therefore they form one matching edge between the two omitted leaf groups. Given that edge and the retained center, the two other leaves are uniquely supplied by the cross-group matchings. They are distinct because an adjacent pair has no common neighbor. The result is a pentagon, induced by girth five. No two pentagons can use the same edge.

For each chart build a six-option bank for each of the five retained centers. Test two options by checking that their edges from the omitted matching are distinct and that there is no host edge between their five-vertex sets. Different choices of omitted matching edge and different retained centers already give disjoint vertices, by the matching property. Thus pair compatibility is also sufficient for the full five-pentagon star. The replay tests all 10,500 pair tables; each is a permutation. Choosing the first option gives exactly six full continuations across all depths, and exactly one for each unused matching edge. Because every full continuation is recorded and pair maps are permutations, they satisfy composition around any triple of retained centers. This is a finite exact chart calculation, not an unproved transitivity argument.

The [three-branch matching return](https://github.com/eliottcassidy2000/math/blob/3a7bacd485eb2e38b8e3f778c5c6861dcc6a7656/research/moore-three-branch-cover-holonomy-exact-observation.md) keeps the actual permutation, not only its cycle count. Here the similarly named *compatibility* permutations have trivial return, even though the individual physical leaf-match permutations need not. Like the [Ferrers address cube](https://github.com/eliottcassidy2000/math/blob/e6833eb5a56fb7526b04042c590b290a14e88163/research/eight-plane-zeckendorf-ferrers-splitting-line-cube.md), the small marks recover the whole object; unlike that cube the last address is a six-element fiber, not a new independent binary sign.

```js
console.log((()=>{

const bit=Array.from({length:50},(_,i)=>1n<<BigInt(i)),A=Array(50).fill(0n);
const add=(i,j)=>{A[i]|=bit[j];A[j]|=bit[i]};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const index=new Map(bit.map((x,i)=>[x,i])),vs=x=>{const u=[];while(x){let l=x&-x;x^=l;u.push(index.get(l));}return u;}, nbr=A.map(vs);
const N=50;let charts=0, out=new Set, hist={}, omission={}, prefix=[0,0,0,0,0,0];
for(let root=0;root<N;root++){
 const C=nbr[root],L=C.map(x=>A[x]^bit[root]);
 for(let U=0;U<7;U++)for(let V=U+1;V<7;V++){
 charts++;const active=Array.from({length:7},(_,j)=>j).filter(j=>j!==U&&j!==V);
 const pairs=vs(L[U]).map(x=>[x,index.get(A[x]&L[V])]);
 const options=active.map(j=>pairs.map(([x,y])=>{
   const b=index.get(A[x]&L[j]), c=index.get(A[y]&L[j]), vertices=[C[j],x,y,b,c];
   if(new Set(vertices).size!==5)throw "not pentagon";
   return [vertices.reduce((s,i)=>s|bit[i],0n),vertices.reduce((s,i)=>s|A[i],0n)];
 }));

 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
  const matrix=options[i].map(([s,z],u)=>options[j].map(([q],v)=>+(u!==v && !(q&z))));
  if(matrix.some(row=>row.reduce((a,b)=>a+b,0)!==1)||matrix[0].some((_,v)=>matrix.reduce((s,row)=>s+row[v],0)!==1))throw "not a permutation";
 }
 const counts=Array(6).fill(0);
 function walk(j,m,z,used){
  prefix[j]++;
  if(j===5){const left=31-Math.clz32(63^used);counts[left]++;const keep=m|bit[root];if(out.has(keep))throw "duplicate";out.add(keep);const p=vs(keep).filter(i=>i<25).length;hist[p]=(hist[p]??0)+1;return;}
  for(let u=0;u<6;u++)if(!(used&(1<<u))){const [s,v]=options[j][u];if(!(s&z))walk(j+1,m|s,z|v,used|(1<<u));}
 }
 walk(0,0n,0n,0);
 const key=counts.join(',');omission[key]=(omission[key]??0)+1;
 }}
return {charts,size:out.size,hist,omission,prefix};
})());
```
