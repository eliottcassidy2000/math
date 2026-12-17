# Exact dyadic singleton loss laws through stable clock 32

Extend the [fixed septenary decimation](https://github.com/eliottcassidy2000/math/blob/4c583e40b5a6775c2e0b008c5c601020af07d178/research/ramanujan-lonely-runner-256-cubic-and-septenary-fixed-decimation.md) and [all-dyadic Frobenius lift](https://github.com/eliottcassidy2000/math/blob/1e12bb756bf7a49a6802df123cad4ab5a6ce47fb/research/gauss-lonely-runner-adaptive-cubic-all-dyadic-clocks.md). The lifted lost set is exactly an intersection, not only bounded from above. This gives both a worst-case and a random-mask classification in every odd characteristic whose stable clock is at most 32.

## Exact intersection and p-adic lift

For odd prime p define d=2^v₂(p−1) when p≡1 mod 4 and d=2^(1+v₂(p+1)) otherwise. Write the long clock N=dh and the half-word F(X)=Σ_(j<h) X^j F_j(X^h). For a primitive N-th root ζ let η=ζ^h, a primitive d-th root. The order of p modulo N divided by its order modulo d is exactly h (the 2-adic squaring computation in the all-dyadic source). Consequently 1,ζ,…,ζ^(h−1) is a basis over the short field by [finite-field Frobenius theory](https://math.mit.edu/classes/18.782/2023sp/LectureNotes3.pdf#page=2). Thus F(ζ)=0 iff F_j(η)=0 for every j. The lost long-frequency set is the complete lift of the intersection of the h short lost sets. Repeating a short word on all h lanes attains its exact short loss fraction. For N dividing d, any short loss also lifts to d: replace the half-polynomial G(X) by G(X^(d/N)) times 1+X+⋯+X^(d/N−1), which still has independent sign positions and vanishes at a suitable primitive d-th root.

There is also a marked prime-power statement. Work in the rings of integers of the corresponding unramified p-adic extensions and use Teichmüller roots. The same basis is an integral basis because its reduction is a basis (lift a residue-field basis over the complete DVR). Hence v_p(F(ζ))=min_j v_p(F_j(η)). A p^a failure at a named short root therefore has long-lane probability (c_a/2^(d/2))^h under independent uniform sign bits, where c_a counts short sign words with valuation at least a. This is a tensor product of named local events; merely counting vanished frequencies loses their intersection pattern.

## Classification of characteristics

For d≤32, the only odd primes allowing any loss at any dyadic length are **17** and the **29** primes in the code below. For p=17 the stable base is 16. For the 29 it is 32. In particular all p≡15 mod 32 have full support at *every* dyadic width, not just at 64. The larger-stable-clock cases, p≡1 mod 64 or p≡31 mod 32, are not classified here.

The characteristic screen is an exact norm replay of the [short-sign norm sieve](https://github.com/eliottcassidy2000/math/blob/4cf12cad7a74dfbeb9c399a55dd038723eab2c3e/research/lonely-runner-64-phase-three-cubics-most-characteristics.md): a vanishing primitive value forces p to divide the integer cyclotomic norm. At lengths 1, 2, 4, 8 the only odd factor is 17, first at length 8. At length 16 retain odd factors p≡33 mod 64 or p≡15 mod 32; the latter never occur. The recurrence squares by multiplying G(X)G(−X) and passing to the even powers, taking the resultant down one level. All retained primes actually give zeros, by the marked-root replay; this is not just a necessary list. The norm calculation uses exact integers (coefficient bounds at the four successive levels are at most 16, 2048, 4·2048², and 2·(4·2048²)²<2^53).

## Loss law, not just a list of primes

For p=17, any given short root has exactly 16 vanishing words among 256, and a short word never loses two roots. At clock N≥16 write h=N/16. The probability of any loss is exactly 8·(1/16)^h, and the sharp maximum lost fraction is 1/8.

For p≠97 in the 29-prime list, a short word never loses two roots. At clock N≥32, h=N/32, the law is 16·(c/65536)^h for any loss, with maximum fraction 1/16. Here c=96 for 353, 673, 929; c=64 for 1249, 2081, 2657; c=32 for all other listed primes except 97.

At p=97, a named short root has c=672. Exactly 40 unordered pairs of roots can be lost together. If the roots are indexed by odd exponents mod 32, the ratio of their indices must lie in {3,11,21,29,31}: the three unordered types are inverse pairs (3,11), (21,29) and the involution 31. Each allowed pair has exactly 32 short words and no triple survives as a joint loss. Hence
     
    P(any loss) = 16·(672/65536)^h − 40·(32/65536)^h;
    P(exactly 2h losses) = 40·(32/65536)^h.

The sharp maximum lost fraction is 1/8. The named-root distribution of valuation at least two is (32/65536)^h at 97 and zero at every other characteristic in the classified range. The replay lifts at 17, 97 and 353; all other candidate primes are too large by the short odd-part norm bound 2^17 for length 16, so p² cannot divide it. At 97 the same bound rules out valuation at least three. Odd powering permutes the signed positions, so the named single-root and prime-power counts are uniform across primitive roots even though pair counts have three marked types.

None of these spectral laws asserts a fixed cubic menu or a witness for the continuous Lonely Runner margin. The marks at issue are the root and its entire frequency fiber. Forgetting the marks correctly reports the number of losses but cannot tell which short lanes meet at the same root.

## Exact replay

```js
function table(q,p){
 let z=2;const m=q/2,pow=(x,e)=>{let r=1;for(;e;e>>=1,x=x*x%p)if(e&1)r=r*x%p;return r;};while(pow(z,m)!==p-1)z++;
 const S=[];
 let masks=new Uint32Array(1<<m);
 for(let a=0;a<m;a++){
  const x=pow(z,2*a+1);
  const w=Array.from({length:m},(_,j)=>pow(x,j));
  let s=w.reduce((a,b)=>a+b,0),last=0,n=0;
  for(let i=0;i<(1<<m);i++){
    let g=i^(i>>1);
    if(i){let bit=g^last;s+=2*(g&bit?-1:1)*w[31-Math.clz32(bit)];}
    if(s%p===0){masks[g]|=1<<a;n++;}
    last=g;
  }
  S.push(n);
 }
 const counts={};for(const b of masks)counts[b]=(counts[b]??0)+1;
 const h={};for(const [b,n] of Object.entries(counts)){let t=0;for(let a=Number(b);a;a&=a-1)t++;h[t]=(h[t]??0)+n;}
 return {p,z,c:S[0],h,counts};
}
function liftStats(d,p,z,hist){
 const m=d/2,mod=p*p,P=(a,e,n)=>{let r=1;for(;e;e>>=1,a=a*a%n)if(e&1)r=r*a%n;return r;};
 let w=z;while(P(w,m,mod)!==mod-1)w+=p;
 let V=Array.from({length:m},(_,j)=>P(w,j,mod)), s=V.reduce((a,b)=>a+b,0),last=0,h=0;
 for(let i=0;i<1<<m;i++){
  let g=i^(i>>1);if(i){let bit=g^last;s+=2*(g&bit?-1:1)*V[31-Math.clz32(bit)];}
  if(s%mod===0)h++;last=g;
 }
 return [p,w,h];
}
function norm(a){
 if(a.length===1)return a[0];
 const m=a.length/2,b=Array(m).fill(0);
 const add=(i,t)=>{if(i<m)b[i]+=t;else b[i-m]-=t;};
 for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  add(i+j,a[2*i]*a[2*j]);add(i+j+1,-a[2*i+1]*a[2*j+1]);
 }
 return norm(b);
}
function oddFactors(m){
 const result=new Set(),seen=new Set();
 for(let x=0;x<1<<m;x++){
  let n=Math.abs(norm(Array.from({length:m},(_,j)=>1-2*(x>>j&1))));
  if(n<=0||!Number.isSafeInteger(n)||n%2**(m-1))throw Error("norm");
  n/=2**(m-1);if(n%2===0)throw Error("valuation");
  if(seen.has(n))continue;seen.add(n);
  for(let p=3;p*p<=n;p+=2)if(n%p===0){
   result.add(p);while(n%p===0)n/=p;
  }
  if(n>1)result.add(n);
 }
 return [...result].sort((a,b)=>a-b);
}
const P=[97,353,673,929,1249,1697,2017,2081,2273,2593,2657,3041,3361,4129,5153,5281,6113,7393,8609,8737,10273,11681,13217,16417,16673,16993,17569,17761,49121];
const primes=oddFactors(16).filter(p=>p%64===33||p%32===15);
if(JSON.stringify(primes)!==JSON.stringify(P))throw Error("prime screen");
if([1,2,4,8].map(m=>oddFactors(m).join()).join(";")!==";;;17")throw Error("small norm");
const X=table(16,17);
if(X.z!==3||X.h[0]!==128||X.h[1]!==128||X.c!==16)throw Error("17");
for(const p of P){
 const r=table(32,p);
 const cnt=p===97?672:[353,673,929].includes(p)?96:[1249,2081,2657].includes(p)?64:32;
 if(r.c!==cnt||Object.keys(r.h).join()!==(p===97?"0,1,2":"0,1"))throw Error(p);
 for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
  const a=2*i+1,b=2*j+1;let u=1;while(a*u%32!==b)u+=2;
  const predicted=p===97&&[3,11,21,29,31].includes(u)?32:0;
  if((r.counts[(1<<i)+(1<<j)]??0)!==predicted)throw Error([p,i,j]);
 }
 if([97,353].includes(p)&&liftStats(32,p,r.z)[2]!==+(p===97)*32)throw Error("lift");
}
if(liftStats(16,17,3)[2]!==0)throw Error("lift17");
```
