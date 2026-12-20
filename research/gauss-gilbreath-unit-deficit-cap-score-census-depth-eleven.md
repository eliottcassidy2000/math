# The depth-11 cap-score census

Extend [Hardy's two endpoint conventions](https://github.com/eliottcassidy2000/math/blob/079a70b85e09f17ee6bd54c0d393cffb3d447d07/research/hardy-gilbreath-unit-deficit-all-prime-score-census-depth-ten.md) to depth 11. Here x is the integer base in [0,M], apex M−1, and the tested positive half-gaps are g=x+1. For M≥505 the exact all-prime admissible maxima run over 15,015 stable cap classes:
```
Endpoint score           no tape       1       2      3
distance to {0,M}         4897       108   10010      0
distance to {0,M+1} on g  4897       108    1014   8996
```
This is a full coset census, not a consecutive-prime realization. A witness for the maximum 3 in the shifted score at M≡1 mod 15015 is the transport of the row `501,502,503,504,503,502,503,504,505,0,1,2` from reference cap 505. The reference row itself is not asserted wheel-admissible at cap 505. For instance replace its high values by M plus the same signed defects at M=15016.

There are exactly 10,010 classes with M not divisible by 3. They are exactly the classes attaining unshifted score 2. Indeed H=M+1≡1 mod 3 cannot be attained as a maximum on an admissible H−2 cone at this depth by [Lagrange's obstruction and Cauchy's ambient-cap distinction](https://github.com/eliottcassidy2000/math/blob/7315914720f7de225ae0525c06fda93b8929174d/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md#ambient-versus-attained-cap-at-height-h2). If such a cone uses ambient M but does not attain M, its values are all in {0,M−1} by the exact cap-extreme lemma. It has score at most 1. Counting then forces every remaining cap class to attain 2. Likewise shifted score 3 occurs precisely in a subset of those classes; the remaining 1,014 have shifted score 2.

## Exact reproduction

Use `rows(M,n)` from [Hardy's pinned replay](https://github.com/eliottcassidy2000/math/blob/079a70b85e09f17ee6bd54c0d393cffb3d447d07/research/hardy-gilbreath-unit-deficit-all-prime-score-census-depth-ten.md). Stability holds at M>252+2·126=504 by the same named-cap transport bound. An odd prime >13 cannot be covered by thirteen sites, so (3,5,7,11,13) is the complete test. Residue masks can be prepared per row and then indexed by the CRT cap, without coupling different physical rows.
```js
const n=11,M=505,ps=[3,5,7,11,13],P=15015;
const A=rows(M,n),bank=[];
for(const row of A){
 const b=row.map(x=>+(2*x>M)), e=row.map((x,i)=>x-M*b[i]), ok=[];
 for(const p of ps){
  let mask=0;
  for(let r=0;r<p;r++){
   let m=1,x=0;
   for(let i=0;i<row.length;i++){
    x=(x+b[i]*r+e[i]+1)%p;m|=1<<(x<0?x+p:x);
   }
   if(m!==(1<<p)-1)mask|=1<<r;
  }
  if(!mask)break;
  ok.push(mask);
 }
 if(ok.length===ps.length){
  bank.push({ok,s:[
   Math.min(row[0],M-row[0],row[n],M-row[n]),
   Math.min(row[0]+1,M-row[0],row[n]+1,M-row[n])
  ]});
 }
}
const want=[{"1":108,"2":10010,"-1":4897},{"1":108,"2":1014,"3":8996,"-1":4897}];
for(let j=0;j<2;j++){
 bank.sort((a,b)=>b.s[j]-a.s[j]);
 const hist={};
 for(let r=0;r<P;r++){
  const bits=ps.map(p=>1<<(r%p));
  let k=-1;
  for(const a of bank)if(a.ok.every((x,i)=>x&bits[i])){k=a.s[j];break;}
  hist[k]=(hist[k]||0)+1;
 }
 if(JSON.stringify(hist)!==JSON.stringify(want[j]))throw Error(JSON.stringify(hist));
}
if(A.length!==342896||bank.length!==13355)throw Error("bank size");
```
Scaling offsets by 2 is invertible at every tested odd prime. The modular start residues may differ across primes, but the base row and cap are the same; CRT glues only the start.

Three archive cues: [the marked observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps one row throughout the CRT join; [finite-mode sheet covers](https://github.com/eliottcassidy2000/math/blob/a733ee34e276aa8707cd72706d671c580249a361/01-canon/theorems/THM-3398-general-finite-mode-sheet-cover-cochain.md) organize the per-prime masks; and [the exact cap reconstruction](https://github.com/eliottcassidy2000/math/blob/57541ac7215326b926a893e9b6622d48340fb0d0/research/shannon-gilbreath-cap-extreme-full-cone-certificate.md) distinguishes an ambient cap from one actually attained.

## Depth 12: the 429 exceptional large scores

With n=12 and reference M=967, the same complete wheel has the following exact histogram:
```
score convention     no tape    1     3      4     5   6
on x                  4909     96   9581    0   429   0
on x+1                4909     96   1183 8398      0 429
```
Thus the 429 maximum classes attain 5 without the shift and 6 with it. These are the same classes: scores under the shift increase by at most one. Again all 10,010 classes not divisible by three reach the high tier (score at least 3); the other 96 survivors use the ambient-cap phenomenon. A witness reaching both maxima is the transport from reference cap 967 of `949,946,961,966,967,967,967,967,967,0,1,2,5` to any cap M≥967 with M≡29 mod 15015. At depth 12 the replay retains 3,125,106 rows before the wheel and 70,609 with nonempty residue masks at every prime. The same replay applies after changing n,M, bank sizes and the expected histograms in the assertion. Stability holds at M>462+2·252=966. There are 14 sites, and the wheel through 13 is still complete.
