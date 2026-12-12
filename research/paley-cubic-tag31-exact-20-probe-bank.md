# Exactly 20 fixed tags decode Paley cubics over F₃₁

**Twenty fixed source/sink tags suffice to recover every monic irreducible cubic over F₃₁, and no 19 suffice.** The simplest optimal bank keeps precisely the *noncubes*, omitting zero and the ten nonzero cubic residues. There are 1,953 labeled optimal banks, in three affine orbits of sizes 93,930,930.

This extends [Nemenyi's exact 19-tag result over F₂₇](https://github.com/eliottcassidy2000/math/blob/8fa54d8a205647d1a69642dd2af192760f40383e/05-knowledge/results/nemenyi_paley_cubic_tag27_exact_19_probe_bank_20261212.md) and the [distance-seven result at 31](https://github.com/eliottcassidy2000/math/blob/3a4b131d896d3868dbca2d95a6cd89a9082fdfd6/research/paley-cubic-source-sink-tag-code.md). The 27-tag clean bank uses additive trace planes; this 31-tag clean bank uses a multiplicative subgroup. Both read the source/sink sign of a tag c against the three conjugate roots, namely χ(−f(c)), with all comparisons in one specified finite field. These are fixed-menu bounds, not adaptive decision-tree bounds.

## Exact subset certificate

For a pair of distinct cubics f,g let D be the set of tags at which their signs differ. An omission E is unsafe iff it contains at least one such D. Affine changes of tag address preserve safety: multiplying the pullback of a monic cubic by the inverse cube of the scale restores monicity and multiplies **every** sign by the same unit sign, independent of the polynomial. Thus any omission with at least two elements can be normalized to contain 0 and 1.

Store every residual D∖{0,1} in a Boolean table on the other 29 tags. Then take upward closure: for each tag in turn, OR the entry of each subset not containing that tag into the entry of the same subset with the tag adjoined. After all 29 passes, a table entry is set exactly when it contains a marked residual. A packed implementation uses 64 MiB. It considers all 9,920 irreducibles and does not restrict the census to minimum-distance pairs.

There are 63,855 normalized safe omissions of size 10 and 231 of size 11, with no larger safe omissions. Double-counting an ordered pair of distinguished elements gives 231·31·30/(11·10)=1,953 labeled optimal omissions. Affine enumeration gives two free orbits and one orbit of size 93. The latter contains the complement of the noncube bank: the omitted set {0} plus the order-ten multiplicative subgroup has a stabilizer of size 10, accounting for its 93 translates and dilates up to equality. The accompanying direct test checks the noncube bank without using the subset closure.

The order-ten subgroup includes 2 (e.g. 4³=2 mod 31), the same actual residue that determines splitting of x³−2 at this prime. The two tests are still distinct: membership of one number explains the split of that cubic, whereas the complementary bank distinguishes *all irreducible cubics* over this field. This is a shared multiplicative structure, not a local proof of Catalan.

## Standalone replay

```js
function fixed(p){
 if(p<3||p>31)throw Error("p");
 const sq=Array(p).fill(false);for(let i=1;i<p;i++)sq[i*i%p]=true;
 const C=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  let m=0,ok=true;for(let x=0;x<p;x++){const f=(((x+a)*x+b)*x+c)%p;
   if(!f){ok=false;break;}if(sq[p-f])m|=1<<x;
  }if(ok)C.push(m);
 }
 const B=new Uint32Array(2**(p-7));
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
  const e=(C[i]^C[j])>>>2;B[e>>>5]|=1<<(e&31);
 }
 for(const [i,lo] of [0x55555555,0x33333333,0x0f0f0f0f,0x00ff00ff,0x0000ffff].entries())
  for(let j=0;j<B.length;j++)B[j]|=(B[j]&lo)<<(1<<i);
 for(let u=1;u<B.length;u*=2)for(let i=0;i<B.length;i+=2*u)
  for(let j=i;j<i+u;j++)B[j+u]|=B[j];
 function pc(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
 const hist=Array(p+1).fill(0);let k=0, best=[];
 for(let i=0;i<B.length;i++){
  let t=~B[i];while(t){
   const j=31-Math.clz32(t&-t),x=(((i<<5)|j)<<2)|3, z=pc(x);
   hist[z]++;if(z>k){k=z;best=[];}if(z===k)best.push(x);t&=t-1;
  }
 }
 const seen=new Set,types={};let witness, tap=v=>Array.from({length:p},(_,i)=>i).filter(i=>v>>i&1);
 for(const x of best)if(!seen.has(x)){
  const X=tap(x), orbit=new Set;
  for(let a=1;a<p;a++)for(let b=0;b<p;b++){let y=0;for(const t of X)y|=1<<((a*t+b)%p);
    orbit.add(y);if((y&3)===3)seen.add(y);}
  types[orbit.size]=(types[orbit.size]||0)+1;
  if(!witness)witness=X;
 }
 return {p,words:C.length,hist,k,bestNormalized:best.length,labeled:best.length*p*(p-1)/(k*(k-1)),types,witness,kept:p-k};
}
const z=fixed(31);
if(z.words!==9920||z.k!==11||z.hist[10]!==63855||z.bestNormalized!==231||
   z.labeled!==1953||JSON.stringify(z.types)!=='{"93":1,"930":2}'||z.kept!==20)
 throw Error(JSON.stringify(z));
const sq=new Set(Array.from({length:30},(_,i)=>(i+1)**2%31));
const cub=new Set(Array.from({length:31},(_,i)=>i**3%31)), seen=new Set();
let n=0;
for(let a=0;a<31;a++)for(let b=0;b<31;b++)for(let c=0;c<31;c++){
 let ok=true,m=0;
 for(let x=0;x<31;x++){
  const f=(((x+a)*x+b)*x+c)%31;
  if(!f){ok=false;break;}
  if(!cub.has(x)&&sq.has(31-f))m|=1<<x;
 }
 if(ok){seen.add(m);n++;}
}
if(cub.size!==11||seen.size!==9920||n!==9920)throw Error("noncube bank");
console.log({z,cubicOmission:[...cub].sort((a,b)=>a-b),distinctWords:seen.size});
```
