# No 26-lane five-erasure bank comes from a six-site shortening of RM(2,5)

In the [remaining all-weight-eight 26-lane profile](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md), one natural candidate is a rank-nine subcode of the length-32 second-order Reed–Muller code shortened on six positions. **No such subcode even supplies one eligible weight-eight named row.** This excludes the entire stated family, not arbitrary length-26 codes. The unrestricted minimum remains 26 or 27.

For a candidate named word r of weight eight, call a parent word x *bad* if x≠0,r and fewer than six of its ones lie outside r. Every bad word must be outside the putative rank-nine subcode: otherwise that named split-side test fails. The parent shortening has dimension ten, so such a subcode is a hyperplane. If two bad words x,y have a bad sum x+y, no hyperplane can exclude all three; a binary linear functional cannot be 1 on x, y and x+y. The replay finds such a triple for **every** weight-eight word in every shortening chart. This is a local obstruction certificate for each potential row, not a large simultaneous search over bases.

## Ten charts suffice

Index the parent evaluation coordinates by five-bit vectors. Move one of the six removed points to zero and choose a basis from the other five. Their affine rank is 3, 4 or 5, since an affine plane has only four points. In rank 5 all other points are that basis. In rank 4 there is one remaining point, up to axis permutations of weight 2, 3 or 4. In rank 3 choose two of the four nonzero, nonbasis points. These charts are exhaustive; distinct charts need not represent distinct orbits. Affine changes preserve RM(2,5), since substituting affine linear forms into a degree-two Boolean polynomial keeps degree at most two. The ten shortening charts have respectively 90,94,94,90,103,103,103,103,103,103 weight-eight words; each count equals its number of individual rejections.

## Standalone replay

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const mon=[];
for(let m=0;m<32;m++)if(wt(m)<=2){
 let z=0;for(let x=0;x<32;x++)if((x&m)===m)z|=1<<x;
 mon.push(z>>>0);
}
const parent=[0];for(const g of mon)parent.push(...parent.map(x=>(x^g)>>>0));
if(new Set(parent).size!==65536)throw Error("dimension");
const charts=[[0,1,2,4,8,16],...[3,7,15].map(x=>[0,1,2,4,8,x])];
const extra=[3,5,6,7];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)charts.push([0,1,2,4,extra[i],extra[j]]);
const counts=[];
for(const S of charts){
 const mask=S.reduce((z,x)=>(z|(1<<x))>>>0,0);
 const A=parent.filter(x=>(x&mask)===0);
 if(A.length!==1024)throw Error("shortened dimension");
 const R=A.filter(x=>wt(x)===8);
 for(const r of R){
  const bad=A.filter(x=>x!==0&&x!==r&&wt(x&~r)<6),B=new Set(bad);
  if(!bad.some(x=>bad.some(y=>B.has((x^y)>>>0))))throw Error("missing obstruction");
 }
 counts.push(R.length);
}
if(String(counts)!=="90,94,94,90,103,103,103,103,103,103")throw Error("counts");
console.log(counts);
```

## Archive lenses

- [June Reed–Muller tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): replace an unstructured search with an affine evaluation chart that preserves all coordinate marks.
- [Marked affine-flat charts](https://github.com/eliottcassidy2000/math/commit/83b64c1fd0df5e8f21c61f2feed0d2c5ff9d1f68): use a basis to normalize the marked sites, but keep every remainder type.
- [Correlated parity shortening](https://github.com/eliottcassidy2000/math/commit/588f269f1467a444c67aeab75d1614050be9b1ea): test whether all words rejected by one named constraint can lie on the same side of a hyperplane. Here an explicit three-word relation refutes that at every row.
