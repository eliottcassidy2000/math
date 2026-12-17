# Six and seven quartic tracks fit a four-prime wheel, with sharp minimum span

For f(j)=j⁴+3j use the odd sieving bank P={3,5,7,11}. Continue the [five-track minimum-span census](https://github.com/eliottcassidy2000/math/blob/f9f6d56a9580d9ef268652fbbf63269f3ab341de/research/gilbreath-quartic-five-tracks-four-primes-minimum-span.md) and the [separated-track Hall rule](https://github.com/eliottcassidy2000/math/blob/cf4fee25fe36aafd6eae810a37b53b2a22c0c20a/research/gilbreath-polynomial-separated-track-hall-and-sharp-quartic-three-four.md). A bank stops a palette if for every b there is a common index at which every value f(j)+b+d, d in the palette, is divisible by at least one bank prime. A guaranteed checkpoint is a wheel statement, not a prime occurrence.

For distinct even offsets normalized to start at 0, the exact answers in this bank are:

| Tracks | Minimum span | All palettes at that span | Worst-intercept checkpoint horizon |
|---|---:|---|---:|
| 6 | 14 | {0,2,4,10,12,14}, {0,2,6,8,12,14} | 1155 for each |
| 7 | 34 | {0,2,4,10,14,30,34}, {0,4,20,24,30,32,34} | 1155 for each |

The palettes in each row are reflections of one another. For the six-track palettes respectively, intercept residues 22 and 103 have exactly one kill index, 669 and 327. For the seven-track palettes intercepts 24 and 4 have exactly one, 207 and 537. The following verifies the complete finite span minimality, not just existence of a working palette. It also reproduces the previously reported five-track four-palettes-at-span-12 count. Larger spans are not optimized for the horizon.

## Why the finite test is exact

For each prime and fixed intercept, enumerate distinct f(j) residues and convert each to the bitmask of tracks it kills. One prime may hit several tracks exactly when their offsets agree modulo that prime. For each tuple of intercept residues, some selection of one mask per prime must cover the full set. This is equivalent to the simultaneous checkpoint test: the choices of f(j) residues are each attained by some j at that prime, and CRT gives a common j. Conversely a common j gives one mask per prime. Enumerating b modulo the common period enumerates all possible intercept tuples. Thus one failed tuple excludes a palette outright.

```js
const P=[3,5,7,11],q=1155;
const F=x=>x**4+3*x;
const V=P.map(p=>[...new Set(Array.from({length:p},(_,x)=>F(x)%p))]);
function passes(D){
 const H=(1<<D.length)-1;
 const L=P.map((p,i)=>Array.from({length:p},(_,b)=>[...new Set(
  V[i].map(v=>D.reduce((m,d,j)=>(v+b+d)%p?m:m|1<<j,0)))]));
 for(const a of L[0])for(const b of L[1]){
  const U=[...new Set(a.flatMap(x=>b.map(y=>x|y)))];
  for(const c of L[2])for(const d of L[3])
   if(!U.some(x=>c.some(y=>d.some(z=>(x|y|z)===H))))return false;
 }
 return true;
}
function find(n,L){
 let tested=0;
 for(let m=n-1;m<=L;m++){
  const out=[];
  function go(A,i){
   if(A.length===n-1){
    const D=A.concat(m).map(x=>2*x);tested++;if(passes(D))out.push(D);return;
   }
   for(let j=i;j<m-(n-2-A.length);j++)go([...A,j],j+1);
  }
  go([0],1); if(out.length)return [2*m,tested,out];
 }
 throw Error("no witness");
}
const a=find(5,6),b=find(6,7),c=find(7,17);
if(a[0]!==12||a[2].length!==4||
 b[0]!==14||b[1]!==21||JSON.stringify(b[2])!=="[[0,2,4,10,12,14],[0,2,6,8,12,14]]"||
 c[0]!==34||c[1]!==12376||JSON.stringify(c[2])!=="[[0,2,4,10,14,30,34],[0,4,20,24,30,32,34]]")
 throw Error("palette census");
for(const [D,B,X] of [[b[2][0],22,669],[b[2][1],103,327],[c[2][0],24,207],[c[2][1],4,537]]){
 const K=[];for(let j=0;j<q;j++)
  if(D.every(d=>P.some(p=>(F(j)+B+d)%p===0)))K.push(j);
 if(K.join()!==String(X))throw Error("sharp horizon");
}
```

The entire proof stays within the prescribed polynomial rail. The 1,154 intervening surviving positions need not contain prime values, and the real Gilbreath wall need not follow such a palette.
