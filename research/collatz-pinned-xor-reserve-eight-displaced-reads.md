# A pinned XOR reserve needs exactly eight displaced repair reads

On the original twenty-table T=1373 minus board, keep the fourteen physical products and all three [closed XOR reserve products](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md) at phases 2944, 1472, and 1516. **Eight** more distinct physical products in the same square are necessary and sufficient for distance five. This saves one from the [nine-addition centered completion](https://github.com/eliottcassidy2000/math/blob/1fa43cdd748d2f5a295408cc233eef000e8a9161/research/weil-collatz-two-lie-nine-centered-physical-reads.md): 25 total reads when the reserve is pinned, versus [23 with no reserve requirement](https://github.com/eliottcassidy2000/math/blob/2105faea1ba14316105cb9ce5071135eaccadd3e/research/heraclitus_collatz_nine_displaced_reads_sharp_physical_two_error_20261216.md).

The repair uses four distinct projected patterns, each paid for by **two different products**. In decimal bitmask notation they are 1301, 147, 73 and 545. In particular, a code-level permission to repeat a pattern and a physical permission to reread a product are not the same. The eight physical products have largest product 209564616094290258641, below the maximum of the original fourteen.

For the lower bound, allow every integer product in the square, whether factorable or not. After the pinned reads, only eleven labeled pairs are deficient. Their deficits are all 1 or 2. Each quotient bit changes only at a multiple of its table parameter. The complete jump sweep projects every half-open interval to its mask on these pairs and collects the first two available integer products per mask. Two suffice for the relaxation: any third copy of a mask can never improve a threshold of at most two. The dynamic program uses the sets of pairs hit once and twice, processes each mask with its stock of 0, 1, or 2, and counts the minimum number of reads reaching the demands. The integer relaxation already needs eight. The displayed factors attain eight physically, and the replay checks all 190 pairs. This is fixed finite-table decoding, not Collatz descent or an adaptive lower bound.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PB=products(base);
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);

const reserve=[2944n,1472n,1516n].map(y=>y*N/4n), old=[...PB,...reserve];
if([2944n,1472n,1516n].some(y=>y*v/4n>U))throw Error('reserve factor');
const A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){let d=5-dist(old,i,j);if(d>0)A.push([i,j,d]);}
const mask=P=>A.reduce((s,[i,j],k)=>s|((Number((P/m[i]^P/m[j])&1n))<<k),0);
const F=(1<<A.length)-1,D=A.reduce((s,[i,j,d],k)=>s|(d===2?1<<k:0),0);
const spans=new Map();
for(let p=1n;p<=R;){let q=m.reduce((s,h)=>{const z=(p/h+1n)*h;return z<s?z:s;},R+1n);
 const b=mask(p);if(b){if(!spans.has(b))spans.set(b,[]);spans.get(b).push([p,q]);}p=q;
}
function solve(stock){
 const key=F|(D<<A.length);let Q=new Map([[0,[]]]);
 for(const [b,ys] of stock)if(b){
  const T=new Map(Q);for(const [k,L] of Q){
   if(L.length>=9)continue;let one=k&F,two=k>>A.length;
   for(let j=0;j<Math.min(2,ys.length);j++){
    const t=two|(one&b&D),u=one|b;if(t===two&&u===one)break;
    const z=u|(t<<A.length),prev=T.get(z);
    if(!prev||prev.length>L.length+j+1)T.set(z,[...L,...ys.slice(0,j+1)]);
    one=u;two=t;
   }
  }Q=T;
 }
 return Q.get(key);
}
function istock(cap=R){
 const stock=new Map();for(const [b,L] of spans){const q=[];for(const [x,y] of L){for(let p=x;p<y&&p<=cap&&q.length<2;p++)if(!old.includes(p))q.push(p);if(q.length>=2)break;}stock.set(b,q);}return stock;
}
const r=solve(istock());

const witness=[["136485285490908116540","10424440310","13092816634",1301],["136485285490908116541","10448588079","13062557779",1301],["161122164267229293738","10544861802","15279684769",147],["161122164267229293740","16121764324","9994077635",147],["168679489045241924757","10840070979","15560736583",73],["168679489045241924761","15048637243","11208954427",73],["209564616094290258640","12705512990","16493990936",545],["209564616094290258641","16550365937","12662234593",545]];
const extraP=witness.map(([p,x,y,b])=>{
 const P=BigInt(p),i=BigInt(x),j=BigInt(y);
 if(i<1n||j<1n||i>U||j>U||i*j!==P||mask(P)!==b)throw Error('physical factors');
 return P;
});
if(A.length!==11||spans.size!==104||r?.length!==8||new Set([...old,...extraP]).size!==25)throw Error('exact budget');
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist([...old,...extraP],i,j)<5)throw Error('distance');

```

## Exact repair-product ceiling

Among eight-read completions, the least possible largest **new** product is exactly **209564616094290258641**, the product in the bank above. The integer relaxation reaches eight at 209564616094290258634, seven units lower, but the seven successive products 209564616094290258633 through 209564616094290258639 do not split into factors in the square. Removing just those seven numbers, and still allowing every other integer as a relaxation, forces nine reads at ceiling 209564616094290258640. In particular the factorability penalty is exactly seven product units. The restriction is on new products, not the full bank including pinned products.

Append this replay to the first one. The certificate rows give a prime, a Lucas witness, and the already certified prime factors of one less. Trial division or a probabilistic primality test is not needed.

```js
const primeRows=`
3 2 2
5 2 2 2
7 3 2 3
11 2 2 5
13 2 2 2 3
17 3 2 2 2 2
19 2 2 3 3
23 5 2 11
29 2 2 2 7
31 3 2 3 5
37 2 2 2 3 3
41 6 2 2 2 5
43 3 2 3 7
47 5 2 23
53 2 2 2 13
59 2 2 29
61 2 2 2 3 5
67 2 2 3 11
79 3 2 3 13
89 3 2 2 2 11
113 3 2 2 2 2 7
131 2 2 5 13
163 2 2 3 3 3 3
173 2 2 2 43
179 2 2 89
233 3 2 2 2 29
277 5 2 2 3 23
313 10 2 2 2 3 13
317 2 2 2 79
397 5 2 2 3 3 11
467 2 2 233
1879 6 2 3 313
2351 13 2 5 5 47
2441 6 2 2 2 5 61
2729 3 2 2 2 11 31
2797 2 2 2 3 233
7757 2 2 2 7 277
9859 2 2 3 31 53
9871 3 2 3 5 7 47
13913 3 2 2 2 37 47
25409 3 2 2 2 2 2 2 397
27337 5 2 2 2 3 17 67
34231 6 2 3 5 7 163
110951 11 2 5 5 7 317
199081 17 2 2 2 3 3 5 7 79
202933 2 2 2 3 3 3 1879
325667 2 2 11 113 131
332161 13 2 2 2 2 2 2 2 3 5 173
615341 2 2 2 5 11 2797
809423 5 2 41 9871
1029563 2 2 37 13913
1067179 2 2 3 7 25409
1281541 14 2 2 3 5 13 31 53
3321611 2 2 5 332161
7928369 3 2 2 2 2 7 29 2441
15856739 2 2 7928369
18377087 5 2 7 13 37 2729
29881013 2 2 2 7 1067179
38745871 3 2 3 5 131 9859
74281271 7 2 5 7 31 34231
2279335169 3 2 2 2 2 2 2 2 2 11 809423
4482151951 3 2 3 5 5 29881013
10221851041 14 2 2 2 2 2 3 5 19 41 27337
3801193955899 2 2 3 615341 1029563
4896011943013 2 2 2 3 179 2279335169
7804972357103 5 2 17 31 467 15856739
12246262263409 7 2 2 2 2 3 199081 1281541
19051328735844568967 5 2 11 110951 7804972357103
`;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const pow=(a,k,n)=>{let z=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const prime=new Set([2n]);
for(const line of primeRows.trim().split("\n")){
 const [p,w,...g]=line.split(" ").map(BigInt);
 if(g.some(d=>!prime.has(d))||g.reduce((a,b)=>a*b,1n)!==p-1n||
    pow(w,p-1n,p)!==1n||g.some(d=>gcd(pow(w,(p-1n)/d,p)-1n,p)!==1n))throw Error('prime proof');
 prime.add(p);
}
const ban=new Set();
for(const [s,parts] of [["209564616094290258633",["3","3","13","37","59","67","12246262263409"]],["209564616094290258634",["2","7","7","2351","202933","4482151951"]],["209564616094290258635",["5","325667","3321611","38745871"]],["209564616094290258636",["2","2","3","23","74281271","10221851041"]],["209564616094290258637",["11","19051328735844568967"]],["209564616094290258638",["2","31","89","7757","4896011943013"]],["209564616094290258639",["3","18377087","3801193955899"]]]){
 const p=BigInt(s),f=parts.map(BigInt),ds=[1n];
 if(f.some(d=>!prime.has(d))||f.reduce((a,b)=>a*b,1n)!==p)throw Error('factorization');
 for(const d of f)ds.push(...ds.slice().map(a=>a*d).filter(a=>a<=U));
 if(ds.some(d=>d*U>=p))throw Error('factorable');
 ban.add(p);
}
function bounded(cap,excluded){
 const stock=new Map();
 for(const [b,L] of spans){const q=[];
  for(const [x,y] of L){for(let p=x;p<y&&p<=cap&&q.length<2;p++)if(!old.includes(p)&&!excluded.has(p))q.push(p);
   if(q.length>=2)break;}
  stock.set(b,q);
 }
 return solve(stock)?.length??Infinity;
}
if(bounded(209564616094290258633n,new Set())<=8||
   bounded(209564616094290258634n,new Set())!==8||
   bounded(209564616094290258640n,ban)<=8||
   extraP.reduce((m,p)=>p>m?p:m,0n)!==209564616094290258641n)throw Error('exact physical ceiling');
```
