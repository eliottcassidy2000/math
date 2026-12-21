# Delayed failures that genuinely need three omitted primes

[Weil's two-omission witness](https://github.com/eliottcassidy2000/math/blob/7f9192d25a6520aa675fb6e0e98008a5a55939bc/research/weil-gilbreath-two-omissions-delayed-failure-53.md) generalizes to three deletions, and the obstruction is not always a nonzero cubic mixed difference of the height.

Inspect the first 128 actual prefix endpoints from 3. For each, consider the next 16 actual prime positions and every mask deleting one, two or three of them, while leaving the entire old prime prefix and all other advertised future primes intact. Say a mask is minimal if it fails and all of its proper submasks are binary through the same original future position 16. Say a first failure is delayed if the preceding original prime position was retained, so the gap at failure is an actual unmerged gap.

| omissions | tapes | fail | minimal failing | delayed first failure | delayed and minimal |
|---:|---:|---:|---:|---:|---:|
| 1 | 2048 | 13 | 13 | 0 | 0 |
| 2 | 15360 | 214 | 38 | 12 | 12 |
| 3 | 71680 | 1570 | 72 | 87 | 17 |

All 12 delayed minimal two-deletion tapes omit 59 and 67 and first fail at 73 (same absolute tape, different old/future splits). The 17 delayed minimal three-deletion tapes fall into exactly these three absolute patterns:

| first representative prefix | omitted primes | first failure | normalized height | ordinary half-gap at failure | multiplicity of splits |
|---:|---|---:|---:|---:|---:|
| 3 | 19,29,37 | 43 | 2 | 1 | 6 |
| 5 | 29,37,59 | 67 | 2 | 3 | 7 |
| 41 | 59,71,89 | 109 | 2 | 1 | 4 |

At the respective failure endpoints, the eight height values in deletion-mask order 0 through 7 are:
```
0 1 1 1 1 0 0 2
0 0 0 0 0 1 1 2
0 0 1 0 0 1 0 2
```
Their cubic alternating differences are 4, 0 and 2. In the second row **even the integer cubic coefficient is zero**, yet every proper submask stays safe through original position 16 and the full mask fails. At that endpoint the height as a function of the three Boolean deletions is exactly xz+yz; the indicator of height exceeding one is xyz. Thus the threshold can create a truly three-way failure from a quadratic height law. The cubic coefficient alone cannot stand in for the thresholded obstruction.

These are prime-valued tapes with deletions, not failures of the conjecture for consecutive primes. All calculations use literal absolute differences, with no reverse-matching inequality.

## Replay
```js
const Q=128,H=16,W=Q+H,P=[];
for(let x=3;P.length<Q+H;x+=2)if(P.every(p=>x%p))P.push(x);
const masks=[[]];
for(let k=1;k<=3;k++){const M=[];
 function g(i,l,m){if(!l){M.push(m);return;}for(let j=i;j<=H-l;j++)g(j+1,l-1,m|1<<j);}
 g(0,k,0);masks[k]=M;
}
let E=new Int16Array(W),C=new Int16Array(W),
 hit=Array.from({length:4},()=>[0,0,0,0]),types=new Map;
function add(A,L,x){
 for(let i=0;i<L;i++){let d=A[i];A[i]=x;x=Math.abs(x-d);}
 A[L]=x;return x;
}
for(let n=0;n<Q;n++){
 if(n)add(E,n-1,(P[n]-P[n-1])/2);
 const record=new Map;
 for(let k=1;k<=3;k++)for(const m of masks[k]){
  C.set(E);let pr=0,l=n,f=0;
  for(let i=0;i<H;i++)if(!(m>>i&1)){
   let x=(P[n+i+1]-P[n+pr])/2,z=add(C,l++,x);pr=i+1;
   if(z>1&&!f)f=i+1;
  }
  if(!f)continue;
  const a=hit[k];a[0]++;let minimal=true;
  for(let s=(m-1)&m;s;s=(s-1)&m)if(record.has(s)){minimal=false;break;}
  if(minimal)a[1]++;
  let delayed=f>=2&&!(m>>(f-2)&1);
  if(delayed)a[2]++;
  if(minimal&&delayed){
   a[3]++;
   if(k===3){let key=Array.from({length:H},(_,i)=>i).filter(i=>m>>i&1)
      .map(i=>P[n+i+1]).concat(P[n+f]).join(",");
    types.set(key,(types.get(key)||0)+1);}
  }
  record.set(m,f);
 }
}
if(JSON.stringify(hit)!=="[[0,0,0,0],[13,13,0,0],[214,38,12,12],[1570,72,87,17]]"||
 types.get("19,29,37,43")!==6||types.get("29,37,59,67")!==7||
 types.get("59,71,89,109")!==4||types.size!==3)throw Error("census");
```

## Sharp degree bound for any pure deletion interaction

Let the nonnegative integer height f on k Boolean deletion sites be 0 or 1 on every proper mask, with full-mask height H>=2. Work in the multilinear Boolean polynomial algebra, so x_i²=x_i. Then exactly
```
f(f-1) = H(H-1) x_1...x_k.
```
If f has multilinear degree d, the left side has degree at most 2d and the right side has degree k. Thus **d>=ceil(k/2)**. This bound is sharp for arbitrary height tables: partition the sites into two nonempty parts of sizes floor(k/2),ceil(k/2) (k>=2), and add the products of the variables in the two parts. Each proper mask gives at most 1 and the full mask gives 2. No claim is made that such tables are all realizable by prime deletions.

In particular the observed three-way tape with polynomial xz+yz has the **smallest possible degree**. More generally if k=2d and equality holds, the degree-k identity simplifies to
```
sum over unordered complementary d-subsets {A,A^c} of c_A c_(A^c) = H(H-1)/2,
```
where c_A are the degree-d height coefficients. Only complementary top-degree supports can contribute to the full monomial; every unordered pair is counted twice in f². This gives a necessary integral constraint on any putative extremal degree-d four- or higher-deletion witness. Note that this is a constraint on the exact height polynomial, not on its reduction modulo 2.
