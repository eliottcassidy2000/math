# Four fixed distinct reports: sharp modulus ceilings at wider masks

[Ramanujan's mixed-modulus frontier](https://github.com/eliottcassidy2000/math/blob/f7d349f644db3d139cc157e8e2746d83f0f07dd0/research/ramanujan-gilbreath-distinct-address-mixed-fixed-and-adaptive-frontier.md) closes the four-bit common-versus-mixed comparison. The recent [24-bit construction](https://github.com/eliottcassidy2000/math/blob/fa11824987ff1c8d733c4b0e77c3173deefc1330/research/heraclitus-gilbreath-distinct-four-addresses-through-24-and-fault-ceiling.md) proves that four reports work at larger widths using a large common modulus. Here are the small-modulus exact minima for four **fixed, distinct-address** reports protecting the complete mask against one wrong symbol.

| Width | Least common modulus | Least largest modulus, allowing a mix |
|---:|---:|---:|
| 4 | 13 | 11 |
| 5 | 13 | 11 |
| 6 | 17 | 17 |
| 7 | 29 | 25 |
| 8 | 41 | 41 |

For five bits, the only two-modulus menu at the sharp fixed cap 11 is {8,11}. For seven bits, no two-modulus menu attains the sharp cap 25; the displayed bank uses exactly {19,23,25}. The two-modulus menus for four bits are {q,11} with q∈{5,7,8,9,10}. At six bits the mixed and common caps agree, even though [Hardy's adaptive distinct-address tree](https://github.com/eliottcassidy2000/math/blob/a9876dad06a4b82db0967ccaaa93e6af84fe01ad/research/hardy-gilbreath-six-mask-distinct-address-and-clean-latency.md) already works at 11. Thus that drop really needs feedback, not just permission to mix fixed moduli. For seven bits the mixed optimum is composite. At eight bits the mixed and common ceilings coincide again, since no mixed bank with ceiling 40 survives.

## Why the search is complete

Every solution needs distance three. Comparing two masks that differ only at the final bit forces the last three addresses to appear, since no earlier address can read that bit. Hence the fourth address must be earlier. Each of the six pairs of rows must separate all masks: the pair condition is precisely distance three, not an extra restriction. Represent a row by the bitset of mask pairs it fails to separate. Two such rows work together exactly when the bitsets are disjoint. Equal bitsets are interchangeable within each of the three required address groups; they may also be merged across earlier addresses because just one earlier row is taken. This compression preserves logical compatibility even for zero reports and composite moduli. The code tries one vertex from each group and checks all six edges. Guards involving factors congruent to 1 may be deleted without changing any report. Before that search, a row with fewer than 2^width/Q distinct values cannot appear at ceiling Q, by the pair alphabet bound. The same bound excludes Q<sqrt(2^width) outright.

The first moduli and explicit banks below were found with this exact search. I separately verified minimum Hamming distance three for every listed bank by direct symbol comparisons. Each triple is (modulus, address, binary guard as a decimal integer); low guard bit is site j=0. This is an abstract prepared-mask result, not a prime-occurrence claim.

```js
function solve(k,Q,mix,menu){
const N=2**k,G=Array.from({length:4},()=>[]), seen=Array.from({length:4},()=>new Set()),base=4*k-3, words=Math.ceil((N*(N-1)/2)/32);
for(let q=mix?2:Q;q<=Q;q++)for(let s=0;s<4*k;s++){
 if(menu&&!menu.includes(q))continue;
 const i=Math.max(0,s-base+1);if(i>0&&Math.max(1,s+1-4*(k-1))%q===1)continue;
 let S=0,F=Array.from({length:k},(_,j)=>Math.max(1,s+1-4*j)%q);for(let j=0;j<k;j++)if(F[j]!==1)S|=1<<j;
 for(let g=S;g;g=(g-1)&S){if(i>0&&!(g>>(k-1)&1))continue;
  if(2**g.toString(2).replaceAll('0','').length*Q<N)continue;
  let v=new Uint32Array(N);v[0]=1;for(let x=1;x<N;x++){const b=x&-x,j=31-Math.clz32(b);v[x]=v[x^b]*((g&b)?F[j]:1)%q;}
  const size=new Set(v).size;if(size*Q<N)continue;
  let B=new Uint32Array(words),d=0;for(let x=0;x<N;x++)for(let y=x+1;y<N;y++,d++)if(v[x]===v[y])B[d>>5]|=1<<(d&31);
  const key=B.join(',');if(seen[i].has(key))continue;seen[i].add(key);G[i].push({q,s,g,B,size});
 }
}
const ok=(a,b)=>{if(a.size*b.size<N)return false;for(let i=0;i<words;i++)if(a.B[i]&b.B[i])return false;return true;};
const test=(a,b,c,d)=>[a,b,c,d].map(({q,s,g})=>[q,s,g]);
const [E,A,B,C]=G;for(const a of A)for(const b of B)if(ok(a,b))for(const c of C)if(ok(a,c)&&ok(b,c))for(const d of E)if(ok(a,d)&&ok(b,d)&&ok(c,d))return {bank:test(a,b,c,d),sizes:G.map(x=>x.length)};
return {bank:null,sizes:G.map(x=>x.length)};
}
if(solve(8,40,true).bank)throw Error("mixed ceiling 40");
const targets=[[4,false,13,[[13,13,14],[13,14,15],[13,15,13],[13,5,3]]],[4,true,11,[[7,13,12],[8,14,15],[7,15,11],[11,9,7]]],[5,false,13,[[13,17,29],[13,18,27],[13,19,23],[13,13,14]]],[5,true,11,[[11,17,23],[8,18,30],[11,19,25],[11,13,15]]],[6,false,17,[[17,21,61],[17,22,54],[17,23,63],[17,15,15]]],[6,true,17,[[13,21,56],[13,22,63],[17,23,55],[17,15,15]]],[7,false,29,[[29,25,127],[29,26,124],[29,27,111],[29,17,27]]],[7,true,25,[[19,25,119],[23,26,125],[25,27,75],[23,23,62]]],[8,false,41,[[41,29,255],[41,30,190],[41,31,255],[41,25,85]]]];
for(const [k,mix,Q,bank] of targets){
  // Mixed ceilings are monotone; common ones are not.
  const lo=Math.ceil(Math.sqrt(2**k));
  for(let h=mix?Q-1:lo;h<Q;h++)if(h>=lo&&solve(k,h,mix).bank)
    throw Error("smaller ceiling "+[k,mix,h]);
  if(!solve(k,Q,mix).bank)throw Error("missing bank "+[k,mix,Q]);
  if(new Set(bank.map(z=>z[1])).size!==4 || Math.max(...bank.map(z=>z[0]))!==Q)
    throw Error("physical rows");
  const N=2**k;
  const report=([q,s,g],x)=>Array.from({length:k},(_,j)=>((g&x)>>j&1)?Math.max(1,s+1-4*j):1)
    .reduce((z,f)=>z*f%q,1);
  const values=bank.map(a=>Array.from({length:N},(_,x)=>report(a,x)));
  for(let x=0;x<N;x++)for(let y=x+1;y<N;y++)if(values.filter(v=>v[x]!==v[y]).length<3)
    throw Error("short distance "+[k,x,y]);
}
for(const [k,Q,expected] of [[4,11,[5,7,8,9,10]],[5,11,[8]],[7,25,[]]]){
 const z=[];for(let q=2;q<Q;q++)if(solve(k,Q,true,[q,Q]).bank)z.push(q);
 if(String(z)!==String(expected))throw Error("menu "+k);
}
```
