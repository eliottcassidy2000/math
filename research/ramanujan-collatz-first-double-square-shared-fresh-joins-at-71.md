# The first shared fresh joins carrying two integer square chords are at length 71

For the two marked first-thirteen branch progressions, using ordinary smaller fresh rivals and restricting both joins to at most R inverse moves, the first simultaneous **integer square chords and shared fresh joins** occur at **R=71**, at landings **5 and 13** on branch 12. Both earliest overlapping ternary cylinders give infinitely many such positive seeds. The two rivals need not themselves be squares. This does not assert a witness in the narrower nondescending depth-64 no-111 corridor; the particular Pell subfamilies below do not stay in that deeper corridor.

The [exact compatibility graph](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md) leaves only 5/13 and 12/13, both on branch 12. Use the [original reverse-affine search](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md), but build the antichain for landing 13 first. For other landings, discard a cylinder only if neither it nor any extension can meet the landing-13 antichain. This is exact: a partial cylinder meets the antichain if it is an ancestor or descendant of a retained cylinder. At 70 no intersection survives. At 72 just two overlap rows occur, both 5/13; their maximal inverse lengths are 71 (the other lengths are 65 and 70), so they already occur at 71. The branch-14 complete chord obstruction and all other incompatible pairs need no reverse search.

## One period and two compact integral powers

Write the branch as x=x₀+Sv with x₀=1019+512·3¹⁴·12 and S=8192·3¹⁴. The two rows require v=693064755647 or 7208444259323 mod 3²⁸. On the known 5/13 negative norm ray, D=125995, N=2281206375, X=27875a, Y=80b, use the positive representative from the graph proof and its positive fundamental unit U. For k₀=203925, an exact preservation step on the earlier chord verification modulus is H=15290200741155840000000. At exponent **k₀+Ht**, choose t=21304698158659 or 5937922742800 respectively. The check below verifies the stronger modulus directly, with both square roots from the *same* integral power. This matches the [independent surjective ternary theorem](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md) but provides a compact explicit exponent per row.

To see infinitude, one may add any multiple of the unit's period mod the enlarged verification modulus to either exponent. The reconstructed seeds grow without bound, their chords are squares by the exact norm, and the inverse-word audit proves the two actual rivals remain positive and smaller on the entire eligible cylinder. Freshness holds because both words start by E at an odd incoming edge in the original forward orbit.

## Exact replay

First load the definitions `census,canon,join,real` from the original shared-cylinder note (omit its final test loop). The following patch adds the exact cylinder intersection guard. The final block uses the first certificate, `census` norm table (name it `normTable` to avoid the reverse routine), `unit,pow,mul,mod` from the compatibility graph note.

```js
const search=Function(real.toString()
 .replace("function census(R,r0)","function census(R,r0,J,allow)")
 .replace("if(!(r0===12?[5,10,12,13]:[5,8,10]).includes(j))continue;","if(!J.includes(j))continue;")
 .replace("n++;const X=","n++;if(!allow(r,M))return;const X=")
 +"\nreturn census;")();
function scan(n){
 const base=canon(search(n,12,[13],()=>true)[0].hits);
 const own=new Set(base.map(([r,m])=>r+":"+m)),shadow=new Set;
 for(const [r,m] of base)for(let p=m;p>=1n;p/=3n)shadow.add(r%p+":"+p);
 function allow(r,m){
  if(shadow.has(r+":"+m))return true;
  for(let p=m/3n;p>=1n;p/=3n)if(own.has(r%p+":"+p))return true;
  return false;
 }
 return search(n,12,[5,12],allow).map(z=>join(canon(z.hits),base));
}
let tab=[["693064755647","00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111","21304698158659"],["7208444259323","00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111","5937922742800"]];
if(scan(70).some(a=>a.length))throw Error("early overlap");
const [five,twelve]=scan(72);
if(twelve.length||! (five.length===2&&five.every(([x,y,c],i)=>
 String(c[0])===tab[i][0]&&c[1]===3n**28n&&x[3]===tab[i][1]&&y[3]===tab[i][2]
 &&x[2]===71&&y[2]===[65,70][i])))throw Error("overlap");

const [name,,A,C,k,,point]=certs[0],{a,K,D,N}=normTable.find(row=>row.name===name);
const U=unit(D),x0=1019n+512n*3n**14n*12n,S=8192n*3n**14n;
const W=S*3n**28n,H=15290200741155840000000n,M=a*a*K*A*W;
if(point[0]**2n-D*point[1]**2n!==-N)throw Error("norm");
for(const [r,w5,w13,t] of tab){
 const x=x0+S*BigInt(r),e=k+H*BigInt(t),[X,Y]=mul(point,pow(U,e,D,M),D,M);
 if(X%a||Y%K||mod(32n*(X/a)**2n-C-A*x,A*W))throw Error("same power mark");
 let y=x,b=W;const land={};
 for(let j=1;j<=13;j++){
  if(b%2n)throw Error("forward slope");
  const odd=y%2n;
  if(odd){y=(3n*y+1n)/2n;b=3n*b/2n;}else{y/=2n;b/=2n;}
  land[j]=[y,b,odd];
 }
 for(const [j,w] of [[5,w5],[13,w13]]){
  let [y,b,odd]=land[j];
  if(!odd||w[0]!=="0")throw Error("freshness");
  for(const c of w){
   if(c==="0"){y*=2n;b*=2n;}
   else{if(y%3n!==2n||b%3n)throw Error("inverse validity");y=(2n*y-1n)/3n;b=2n*b/3n;}
  }
  if(y<=0n||y>=x||b<=0n||b>=W)throw Error("strict smaller");
 }
}
```
