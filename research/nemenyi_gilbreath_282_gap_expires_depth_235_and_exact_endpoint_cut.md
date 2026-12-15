# A consecutive-prime window that defeats the depth-235 Gilbreath cap

The [fifteen-million-prime replay](https://github.com/eliottcassidy2000/each-problem/blob/bef19b06b037dcb8557b59915c38b56eb475a64d/gilbreath/packed-wall-fifteen-million-primes-cap-frontier.md) finds a global cap-four row at depth 235. This row does **not** stay capped as the prime prefix grows. In unnormalized units, the 235 raw gaps from 436272743 to **436277819** fold to **6**. The ending prime has rank 23,163,519 (counting 2); this is an upper bound on the rank where the depth-235 certificate expires, not a claim of the first such rank. The larger-parent ancestry selects the actual 282 gap (436273009, 436273291) and pays total toll 276. The straight cone beginning at the 282 gap is stronger: at the same depth its ending prime is 436278107 and its height is **14**. At depth 244 the shifted window from 436272943 to 436278163 still has height **6**, so even depth 244 is not a uniform cap-four handoff for prefixes containing that prime. A cap-four row, once reached on a given prefix, would persist by the elementary maximum bound. None of these is a failure of the wall anchored at 2.

## A sharp one-gap bound for the straight cone

Freeze the entire right-hand gap tape and call the first gap (H). Write (b_1,ldots,b_{d-1}) for the left-edge entries of successive folds of the frozen tape, starting at its first unfurled gap. The cone output is the iterated composition (Hmapsto |H-b_1|mapstocdotsmapsto|cdot-b_{d-1}|).

**Reverse cap test.** Start with (C=4), and scan the drivers in reverse order. If (ble C), then (|x-b|le C) for (xge0) if and only if (xle C+b). Replace (C) by (C+b). If every step passes, the exact original acceptance interval is ([0,4+sum b_i]), rather than merely a large-(H) approximation. A failed reverse step cannot be treated as an initial interval, because its lower endpoint is then strictly positive.

All reverse steps pass in the following actual prime flanks. The (H)-intervals are deterministic calculations holding that flank fixed; only (H=282) is asserted to be prime-realized here.

| Depth | Ending prime from 436273009 | Driver sum | Largest accepted hypothetical (H) | Actual output |
| ---: | ---: | ---: | ---: | ---: |
| 235 | 436278107 | 268 | 272 | 14 |
| 241 | 436278163 | 276 | 280 | 6 |
| 244 | 436278217 | 280 | 284 | 2 |
| 245 | 436278229 | 280 | 284 | 2 |

The depth-244 comparison is useful: the straight cone is cold (2), but the cone shifted left is hot (6). So cooling the marked donor on its straight edge does not certify that the staggered collar has cooled. The exact reverse cutoff is a way to turn a derived prime-gap bound into a straight-edge certificate. It does not supply that prime-gap bound. At depth 235, keeping just the mod-four parity of the drivers gives a minimum toll of 236, short of the exact 268 by 32; the missing magnitude is material.

## Standalone local replay

```js
const p=[];
for(let x=436272601;x<=436280001;x+=2){
  let q=3;
  for(;q*q<=x && x%q;q+=2){}
  if(q*q>x)p.push(x);
}
const f=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const initial=p.slice(1).map((x,i)=>x-p[i]);
function cone(start,d,end,height,loss){
  const i=p.indexOf(start), A=[initial.slice(i,i+d)];
  if(i<0||p[i+d]!==end)throw Error("end");
  while(A.at(-1).length>1)A.push(f(A.at(-1)));
  let j=0,toll=0;
  for(let k=A.length-1;k>0;k--){
    const x=A[k-1][j],y=A[k-1][j+1];
    toll+=Math.min(x,y);j+=+(y>x);
  }
  if(A.at(-1)[0]!==height||toll!==loss||p[i+j]!==436273009||p[i+j+1]!==436273291)throw Error("cone");
}
cone(436272743,235,436277819,6,276);
cone(436273009,235,436278107,14,268);
cone(436272943,244,436278163,6,276);
const j=p.indexOf(436273009);
let a=initial.slice(j+1), b=[];
for(let k=0;k<244;k++){b.push(a[0]);a=f(a);}
for(const [d,end,sum,h] of [[235,436278107,268,14],[241,436278163,276,6],[244,436278217,280,2],[245,436278229,280,2]]){
  const drivers=b.slice(0,d-1);
  let C=4;
  for(const x of drivers.slice().reverse()){if(x>C)throw Error("not an interval");C+=x;}
  if(p[j+d]!==end||C!==4+sum||drivers.reduce((x,y)=>Math.abs(x-y),282)!==h)throw Error("boundary");
}
if(2*b.slice(0,234).filter(x=>x%4===2).length!==236)throw Error("parity toll");
```
