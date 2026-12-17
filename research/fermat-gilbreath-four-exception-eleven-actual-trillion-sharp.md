
# Actual residue-zero prime runs: four size-12 gaps attain eleven through height 10^12

**Result.** For starts at or below 10^12, the actual maximum is **11 consecutive primes**. The exact four starts reaching 11 are 159262433347, 286644760733, 350087684899 and 769838209033. Their next gaps are 22, 50, 28 and 4 respectively, so none extends in this sector. Here full gaps are at most 10 except for at most four 12s, and consecutive absolute half-gap differences must vanish modulo 3. At larger heights the all-height bracket is **11–14**.

This fills the 11–13 gap in the [earlier trillion-height check](https://github.com/eliottcassidy2000/math/blob/5ac6172ea3d55273027745f8f5719f5ee105e08b/research/gilbreath-residue-zero-three-four-exception-ceilings-trillion-sieve.md), which treated the two 14-site maximal templates but not the shorter four-defect shapes. The underlying [wheel frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md) remains the all-height upper bound. This does not settle Gilbreath.

## Reduce to prefixes, not maximal templates

After the small starting primes are handled directly, three prime sites force the common half-gap residue to be zero modulo 3. Otherwise they would occupy all three residues modulo 3. Thus the full gaps are 6 and 12. Enumerate all ten-gap words with at most four 12s, keeping precisely those not covering a full residue system for 5, 7, 11, 13, 17, or 19. Larger primes cannot be filled by eleven points. There are ten words, in five reflection pairs. At each possible start, test all eleven marked sites and then every skipped even offset between them. An odd offset from an odd start is even and composite. Seventeen marked tuples survive; thirteen have extra primes. Scanning the next gap on each consecutive witness rules out twelve or more. This prefix reduction explains why searching only maximal wheel shapes cannot give the actual maximum.

## The first witness and its retained mark

From 159262433347 the offsets are 0,6,12,24,30,36,42,54,66,72,84. Its seven even interior sites not killed by the wheel through 19 have least prime factors:
`[[10,2503],[34,31],[40,419],[52,107],[64,47],[70,83],[76,89231]]`
(entries are [offset, prime divisor]). All named primes and intervening composites were also checked by independent trial division.

Divide full gaps by six. After one absolute-difference row the entries are binary, so in this *actual* run XOR gives the exact integer quotient at every later depth, not just a residue. With e the 12-gap indicator, at positive depth t the quotient is (I+S)^t e over F2, then read as 0 or 1. The depth-nine apex reads e_0+e_1+e_8+e_9. It gives one at the first and third witnesses, zero at the other two. In half-gap units those apex values are 3 and 0. Even the same actual prime-run length and defect budget do not fix the apex. None of these interior triangles is the leading wall rooted at prime 2.

## Reproducible sieve

For starts above 23, use CRT to keep all residues modulo 23# avoiding the marked zero classes. Screen by primes 29 through 257, then use deterministic strong-pseudoprime testing below the [Jaeschke bound](https://doi.org/10.1090/S0025-5718-1993-1192971-8). The finite test below checks the full list, the next gaps, and the starts at or below 23. All numbers used as JS Numbers are exact integers; modular exponentiation uses BigInt.

```js
const ps=[], mark=new Uint8Array(10000);
for(let p=2;p<mark.length;p++)if(!mark[p]){ps.push(p);for(let k=p*p;k<mark.length;k+=p)mark[k]=1;}
function pow(a,b,m){let z=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)z=z*a%m;return z;}
function prime(x){
 const n=BigInt(x);if(n<2n)return false;if(!(n&1n))return n===2n;
 let t=n-1n,s=0;while(!(t&1n)){t>>=1n;s++;}
 for(const b of [2n,3n,5n,7n,11n,13n,17n]){if(n===b)continue;let z=pow(b,t,n);if(z===1n||z===n-1n)continue;let y=1;for(;y<s;y++){z=z*z%n;if(z===n-1n)break;}if(y===s)return false;}
 return true;
}
function search(L,lo,hi){
 let m=1,R=[0];
 for(const p of ps.slice(0,9)){const W=[],v=Uint8Array.from({length:p},(_,r)=>+L.every(o=>(r+o)%p));for(const r of R)for(let j=0;j<p;j++){let n=r+j*m;if(v[n%p])W.push(n);}R=W;m*=p;}
 const F=ps.filter(p=>p>=29&&p<=257).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+L.every(o=>(r+o)%p))]);
 const I=Array.from({length:(L.at(-1)-2)/2},(_,i)=>2*i+2).filter(x=>!L.includes(x)),hits=[];
 for(let z=Math.floor(lo/m)*m;z<=hi;z+=m)for(const r of R){
   const n=z+r;if(n<lo||n>hi)continue;
   if(!F[0][1][n%29]||!F[1][1][n%31]||!F[2][1][n%37])continue;
   let j=3;for(;j<F.length;j++){const [p,v]=F[j];if(!v[n%p])break;}
   if(j===F.length&&L.every(o=>prime(n+o)))hits.push([n,I.filter(o=>prime(n+o))]);
 }
 return hits;
}
let T=[];
for(let m=0;m<1024;m++){
 if(m.toString(2).replace(/0/g,"").length>4)continue;
 let L=[0];for(let i=0;i<10;i++)L.push(L.at(-1)+6+6*((m>>i)&1));
 if([5,7,11,13,17,19].every(p=>new Set(L.map(x=>x%p)).size<p))T.push(L);
}
const S=ps.filter(p=>p>=3&&p<200);
for(let i=0;S[i]<=23;i++){
 const g=S.slice(i+1,i+11).map((p,j)=>p-S[i+j]);
 if(g.every(x=>x<=12&&(x-g[0])%6===0)&&g.filter(x=>x===12).length<=4)throw Error("small witness");
}
const expected=[[[10183088771,[50]],[262476239741,[2,20]]],[],[[122599229089,[22,64]],[165795316079,[2,38]],[350087684899,[]],[778233239099,[8,32,50]]],[[769838209033,[]],[952783883273,[80]]],[[155957321543,[14,20,74,80]],[263206958093,[74]],[286644760733,[]],[553134785513,[8,74]]],[[1147541371,[28]]],[],[[670133690827,[16]]],[[2089240457,[2,20,62]],[159262433347,[]]],[[1147541359,[40]]]];
const found=T.map(L=>search(L,24,1e12));
if(JSON.stringify(found)!==JSON.stringify(expected))throw Error(JSON.stringify(found));
const exact=[];
found.forEach((row,i)=>row.forEach(([n,h])=>{if(h.length)return;
 const last=T[i].at(-1);let g=2;while(!prime(n+last+g))g+=2;
 exact.push([n,i,g]);}));
exact.sort((a,b)=>a[0]-b[0]);
if(JSON.stringify(exact)!=="[[159262433347,8,22],[286644760733,4,50],[350087684899,2,28],[769838209033,3,4]]")throw Error(exact);
```
