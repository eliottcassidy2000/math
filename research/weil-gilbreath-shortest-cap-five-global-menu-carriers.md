# Exact shortest carriers for the four global cap-five menus

The [global cap-five classification](https://github.com/eliottcassidy2000/math/blob/b495d65c2c92077dce5adfde1ed38590a0b267ae/research/weil-gilbreath-cap-five-carrier-obstructions-all-primes-from29.md), also obtained [independently by Shannon](https://github.com/eliottcassidy2000/math/blob/8f55902cee74d3f09ba5482895fe5ccae86e6dce/research/shannon-gilbreath-cap-five-global-prime-compatibility-flag-complex.md), has four maximal menus. There is no **length** surcharge from the entire prime tail: the shortest possible site count for the respective finite core equals the minimum for one carrier omitting a class at every prime in the full corresponding maximal menu.

| Core | All phases | Minimum sites | Phases attaining that minimum on the core |
|---|---:|---:|---:|
| 29,31,53,59 | 18 | 165 | 4 |
| 29,47,53,59 | 44 | 164 | 6 |
| 31,37,41,43,53,59 | 8 | 163 | 8 |
| 37,41,43,47,53,59 | 8 | 162 | 4 |

For a fixed feasible root phase, starting at 0 and repeatedly taking the furthest allowed position at half-distance at most five minimizes step count. The furthest-successor map is monotone on a connected component, so no other path can be farther at any given step. This gives a lower bound on every carrier under any larger wheel, by the exact small-core phase scan. The four literal words attain it and omit a class at every prime from 61 up to their site count, after which omission is automatic. Thus the bounds are exact even with the whole tail requirement. This does not optimize the marked packing or prescribe an actual consecutive-prime sequence.

```js
const rows=[
  [
    [
      29,
      31,
      53,
      59
    ],
    "34545451545151533435345153435454545154515154245334545453453343534333515454533433545345424333545151533453343353453454545334515153345334545453454543534515154543545454",
    165,
    18,
    4
  ],
  [
    [
      29,
      47,
      53,
      59
    ],
    "3454545154515153334534515343545454515451515424533454545345333453454515454533433545345424351545151542453343353435454545334515153345334545453454543543515154543545454",
    164,
    44,
    6
  ],
  [
    [
      31,
      37,
      41,
      43,
      53,
      59
    ],
    "345454534545153343534545435435334515433515334353454545345333435435151545453343354534542433545451515453343353453454545334515154515154545453454543534515154543545454",
    163,
    8,
    8
  ],
  [
    [
      37,
      41,
      43,
      47,
      53,
      59
    ],
    "34545453454515334353451534354545451543351533453345454354533343545451545453343354534542433545451545453433534354545453345151533453345153453454543543515154543545454",
    162,
    8,
    4
  ]
];
const B=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const ok=A=>A[0]===0&&A.at(-1)===625&&A.every((a,i)=>!i||a-A[i-1]<=5);
function count(A){let at=0,k=1;for(let i=1;i<A.length;i++)if(i===A.length-1||A[i+1]-at>5){at=A[i];k++;}return k;}
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);
for(const [M,w,best,n,atbest] of rows){
 let L=0,min=Infinity,c=0;
 function visit(i,A){if(i===M.length){L++;let q=count(A);if(q<min){min=q;c=0;}if(q===min)c++;return}
  const p=M[i];for(let r=0;r<p;r++){const T=A.filter(s=>(r+2*s)%p);if(ok(T))visit(i+1,T);}
 }
 visit(0,B);if(L!==n||min!==best||c!==atbest)throw Error("phase-minimum");
 let s=0,V=[0];for(const g of w)V.push(s+=+g);
 if(!ok(V)||V.length!==best||V.some(s=>!B.includes(s)))throw Error("word");
 for(const p of [...M,...Array.from({length:best-60},(_,i)=>i+61).filter(prime)])
  if(new Set(V.map(s=>(2*s)%p)).size===p)throw Error("missing admissibility");
}
```
