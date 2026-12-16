# Exact cell counts at the 30-wrap distance ceilings

For the **absolute parity-incidence** code, distinct physical products under the selected-product cap, the two ceilings now have exact lengths:

| Model | Target distance range | Exact minimum cells |
|---|---:|---:|
| Original fixed root, at the sharp ceiling radius | 350–441 | 7d−745 |
| Original affine root family, stock fully realizable | 468–540 | 7d−972 |

In particular, **2,342** cells reach distance **441** at fixed-root radius **15,216,977**, and **2,808** cells reach distance **540** on infinitely many moving roots on each rail. These are separate stock constraints. The first formula remains the lower bound in the full common fixed-root square and the witnesses fit its stated smaller radius. Neither model is the raw hidden-order decoder.

## Ten cuts certify a bound with eight stock constraints

Give weight 2 to differences 4,32,64,128 and weight 1 to differences 1,2,8,256,512,779. Their total weight is 14. Each available mask hits weight at most 2, except for the eight masks 5,36,72,96,208,260,386,584, which each hit weight 4. Therefore, writing n_a for the number of products of mask a,

    14d ≤ 2n + 2 ∑_(a exceptional) n_a.

The eight stocks sum to 745 on the fixed board and 972 in the moving-root family. This gives the two lower bounds and proves every bank attaining one of these affine bounds **must exhaust all eight exceptional stocks**. In particular the lower bound still charges a physically different product if it repeats a mask; it prices actual finite stock rather than assuming distinct masks.

## Exact realization

The stock C below is computed by the [fixed-root factor census](./collatz-thirty-wrap-absolute-distance-finite-capacity-441.md): each triple gives mask, full common-square stock, and stock at the stated sharp radius. Enumerate the integer products in the strips and give each product to its closest factor pair. Selecting the first y_a different valid products of each mask realizes any listed vector y at the stated radius.

The stock T is computed by the [stable affine interval sweep](./collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md), the same on both rails. Place the chosen y_a products on the same arithmetic progression by the distinct-prime CRT lift described there and in the [moving-root ceiling proof](./collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md). This chooses actual roots, not independent orders. It factors each selected product in the common square, not in a prescribed small aperture.

The four witness lines in S are [lower endpoint, upper endpoint, base counts, per-distance increment]. The first two use the fixed stock, the last two the moving stock. Every capacity inequality and every one of the 1,023 distance inequalities is affine in d on a given line. Checking both endpoints certifies every integer between, including simultaneous factorability by the stock results. The numerical solver was only a witness finder; the replay consists of integer arithmetic.

```js
const C=[[1,3995,3995],[2,791,791],[3,105,105],[4,519,519],[5,98,98],[8,2642,2641],[9,201,201],[10,88,88],[16,3547,3547],[18,107,107],[32,2380,2380],[36,156,156],[48,193,193],[64,1025,1025],[72,51,51],[80,118,118],[96,126,126],[128,363,363],[144,88,88],[208,81,81],[256,1815,1815],[257,105,105],[258,47,47],[260,74,74],[386,101,101],[512,84,84],[520,115,115],[530,69,69],[584,58,58],[768,115,115]], T=[[1,4920],[2,984],[3,132],[4,648],[5,132],[8,3252],[9,264],[10,108],[16,4392],[18,132],[32,2976],[36,216],[48,252],[64,1296],[72,60],[80,144],[96,156],[128,444],[144,108],[208,108],[256,2208],[257,132],[258,60],[260,96],[386,132],[512,96],[520,144],[530,84],[584,72],[768,144]], S=[[350,400,[41,24,105,22,98,0,88,38,0,13,0,156,68,1,51,33,126,82,86,81,49,18,0,74,101,0,115,69,58,108],[0,0,0,1,0,0,0,1,0,0,0,0,1,1,0,0,0,1,0,0,0,1,0,0,0,1,0,0,0,0]],[400,441,[0,82,102,72,98,41,95,40,0,6,0,156,118,9,51,75,126,167,51,81,5,105,0,74,101,43,115,69,58,115],[0,-2,0,1,0,-1,2,0,0,2,2,0,-1,0,0,1,0,2,-1,0,1,-1,1,0,0,1,0,0,0,0]],[470,540,[34,44,110,26,132,0,194,0,0,40,4,216,94,36,60,38,156,124,106,108,38,0,60,96,132,26,144,84,72,144],[0,0,0,1,0,0,0,1,0,0,0,0,1,0,0,1,0,2,-1,0,0,1,0,0,0,1,0,0,0,0]],[468,500,[16,0,122,24,132,32,126,34,0,36,32,216,64,4,60,68,156,120,108,108,18,72,60,96,132,78,144,84,72,90],[0,0,-1,1,0,-1,1,1,0,2,-1,0,2,3,0,-2,0,2,-1,0,0,1,-1,0,0,0,0,0,0,1]]];
const W=[[1,1],[2,1],[4,2],[8,1],[32,2],[64,2],[128,2],[256,1],[512,1],[779,1]];
const E=new Set([5,36,72,96,208,260,386,584]);
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const charge=a=>W.reduce((b,[v,w])=>b+w*par(v&a),0);
if(W.reduce((s,x)=>s+x[1],0)!==14||C.some(([a],i)=>a!==T[i][0]||charge(a)>2+2*E.has(a)))throw Error("dual");
for(let k=0;k<S.length;k++){
 const [lo,hi,x,u]=S[k], cap=k<2?C.map(a=>a[2]):T.map(a=>a[1]), A=C.map(a=>a[0]);
 const credit=cap.reduce((s,c,i)=>s+E.has(A[i])*c,0);
 if(credit!==(k<2?745:972))throw Error("credits");
 for(const d of [lo,hi]){
  const y=x.map((n,i)=>n+(d-lo)*u[i]);
  if(y.some((n,i)=>!Number.isInteger(n)||n<0||n>cap[i])||
     y.reduce((a,b)=>a+b,0)!==7*d-credit)throw Error("stock");
  for(let v=1;v<1024;v++)if(y.reduce((s,n,i)=>s+n*par(v&A[i]),0)<d)throw Error("distance");
 }
}
```

At the upper endpoints, all reads seeing site 9 are forced as well (its available stock equals the target distance). The extra cost compared with the unbounded mask model is not from site 9 alone: the eight saturated caps and the ten-cut inequality explain the steeper cost of each additional unit of distance near the ceilings.
