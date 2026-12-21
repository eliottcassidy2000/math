# The first strong palette collisions are already at seven and eight vertices

[Gauss's one-star family](https://github.com/eliottcassidy2000/math/commit/52cc48d6ae686d6e72cf39f0390f4c8d4ef2fd39) produced actual equal-cover reports; [Euclid's four-slot examples](https://github.com/eliottcassidy2000/math/commit/62ad67f9cabbdfd2447a6cb8e07b2b32c6fbc843) left a 30-versus-60 question. Exhausting every strong tournament up to isomorphism through order eight resolves both. For k=2,3 the first unequal-H collisions occur at **order seven**. For k=4 the first occurs at **order eight**. The exact modulus at order eight is 6, 16, or 30 respectively, even if the decoder knows the order and has the full integer report. In particular the four-slot guarantee 30 is sharp over all orders.

| slots | vertices | identical report | Hamilton counts | exact gap |
|---:|---:|---:|---:|---:|
| 2 | 7 | 1812 | 153, 159 | 6 |
| 3 | 7 | 8649 | 91, 123 | 32 |
| 2 | 8 | 8640 | 627, 621 | 6 |
| 3 | 8 | 62289 | 641, 657 | 16 |
| 4 | 8 | 223584 | 339, 309 | 30 |

The smallest order-seven pair for three slots does not yet kill modulo 32: the only unequal-H bucket there has gap 32. At order eight a single gap of 16 suffices. The two even-slot moduli combine public oddness with the [universal cover-congruence lattice](https://github.com/eliottcassidy2000/math/commit/f2285f4cf8e22e76143bbba6d3c2b768a0bb5a82), which guarantees k²−1 for even k; for three slots the universal modulus is 16. Equality of a full report forces any universally recoverable modulus to divide every Hamilton gap, independently of how nonlinear the decoder is.

## Witness arcs

A row mask at position i contains bit j just when i→j. These pairs are strong.
```
k=2, n=7: [14,60,88,48,97,69,11] and [30,44,88,48,98,69,11]
k=3, n=7: [30,60,88,112,32,5,51] and [110,92,56,112,1,18,52]
k=2, n=8: [30,156,184,112,224,67,135,41] and [142,204,56,176,99,67,141,52]
k=3, n=8: [30,156,56,240,224,67,135,37] and [46,156,88,176,97,198,139,21]
k=4, n=8: [222,188,184,112,224,65,134,40] and [158,92,216,48,32,199,25,90]
```

## Exhaustive minimality

Order-by-order isomorphism counts are 1,1,2,4,12,56,456,6880. Of these, 1,0,1,1,6,35,353,6008 are strong. Build the next order by extending each previous representative in every way; sorting by outdegree and minimizing over its tied groups gives a complete isomorphism key. Count the path register h(S) by a direct vertex-subset DP. For each S let U(S)=Σ_{R⊆S}h(R)h(S−R), and read F2=U(V), F3=Σ h(S)U(V−S), F4=Σ U(S)U(V−S). Both empty registers are one. At each order, group by the integer report and compute Hamilton differences against a representative of each fibre. This yields the gcd of all within-fibre differences without counting all pairs. No use of the cycle formula is required for these checks.

```js
function census(max) {
 let prev=[[0]],report=[];
 for(let n=1;n<=max;n++){
 const cases=n===1?prev:(()=>{const st=new Map;for(const a of prev)for(let out=0;out<1<<(n-1);out++){const b=a.map((v,i)=>v|((!(out>>i&1))<<(n-1))).concat(out);const groups=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)groups[b[i].toString(2).replaceAll("0","").length].push(i);
 const base=groups.flat(),targets=base.map(i=>groups[b[i].toString(2).replaceAll("0","").length]);let min=Infinity,order=[];const go=(len,used,val)=>{if(len===n){if(val<min)min=val;return}for(const i of targets[len])if(!(used>>i&1)){order[len]=i;let z=0;for(let j=0;j<len;j++)z=(z<<1)|((b[i]>>order[j])&1);go(len+1,used|1<<i,val*2**len+z)}};go(0,0,0);if(!st.has(min))st.set(min,b);}return [...st.values()]})();
 let buckets=[null,null,new Map,new Map,new Map],sc=0, collisions=[null,null,[],[],[]]; const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 for(const b of cases){let N=1<<n,F=N-1,D=new Int32Array(N*n),H=new Int32Array(N);H[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){const k=D[s*n+i];H[s]+=k;if(k)for(let j=0;j<n;j++)if((b[i]&~s)>>j&1)D[(s|1<<j)*n+j]+=k;}
 let f=0;for(let s=0;s<N;s++)f+=H[s]*H[F^s];
 let reached=1,back=1;
 for(let t=0;t<n;t++)for(let i=0;i<n;i++){if(reached>>i&1)reached|=b[i];if(b[i]&back)back|=1<<i;}
 if(reached===F&&back===F){
  sc++;const h=H[F];const U=new Int32Array(N);
  for(let t=0;t<N;t++)for(let s=t;;s=(s-1)&t){U[t]+=H[s]*H[t^s];if(!s)break;}
  let g=0,r4=0;for(let s=0;s<N;s++){g+=H[s]*U[F^s];r4+=U[s]*U[F^s];}
  for(const [k,v] of [[2,f],[3,g],[4,r4]]){
   const old=buckets[k].get(v);
   if(old&&old.h!==h)collisions[k].push({f:v,gap:Math.abs(h-old.h),old,new:{h,b}});
   else if(!old)buckets[k].set(v,{h,b});
  }
 }
 }
 report.push({n,count:cases.length,sc,c:collisions.slice(2).map((z,i)=>({k:i+2,count:z.length,gcd:z.reduce((v,p)=>gcd(v,p.gap),0),gaps:[...new Set(z.map(p=>p.gap))].sort((a,b)=>a-b).slice(0,20),examples:[...new Map(z.map(p=>[p.gap,p])).values()].sort((a,b)=>a.gap-b.gap).slice(0,3)}))});prev=cases;
 }
 return report;
}
console.log(census(8));
```

This certifies actual equal-report fibres. It says nothing about which standalone Hamilton counts are missing.
