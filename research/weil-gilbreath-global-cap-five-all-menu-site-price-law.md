# Exact cap-five site price for every compatible prime menu

[The four global cap-five obstruction pairs](https://github.com/eliottcassidy2000/math/blob/b495d65c2c92077dce5adfde1ed38590a0b267ae/research/weil-gilbreath-cap-five-carrier-obstructions-all-primes-from29.md) are (29,37), (29,41), (29,43), (31,47). Keep the 527 mod 1155 root frame, half-span 625, and raw half-gaps at most five. For any finite compatible set S of added primes at least 29, the minimum site count (including both endpoints) is exactly
```
164 + [31 in S]                          if 29 is in S
160 + 2[31 in S] + [43 in S] + [47 in S]  otherwise.
```
No other prime can raise this length, even in combination. The prime 29 changes the baseline by four and discounts the 31 surcharge by one. The primes 37 and 41 affect feasibility via incompatibility with 29 but never length; 53, 59 and every larger prime are invisible to both quantities.

The exact core scan ranges over the 938 viable phase selections on primes 29 through 59. For each it computes the shortest carrier by taking the farthest reachable site at each step: that successor is monotone and dominates any other path after the same number of steps. This gives the formula as a lower bound on all extensions. Eight witnesses suffice for the upper bound: each supports a maximal core at its own length level, and simultaneously omits a residue at every prime at least 61. Verify the latter only through its site count. Each compatible core is contained in a witness core at the predicted price; CRT then accommodates any chosen finite tail.

This completes the cap-five analogue of [Euclid's exact cap-six and cap-seven menu lengths](https://github.com/eliottcassidy2000/math/blob/f47284cf521f415d548d47f47acdb86f68892156/research/euclid-gilbreath-shortest-cap-six-seven-global-carriers.md), including the cap-five intermediate menus not covered by [the four maximal minima](https://github.com/eliottcassidy2000/math/blob/16d7bef11653a9069f92ee320309cf740a09d7c4/research/weil-gilbreath-shortest-cap-five-global-menu-carriers.md). The [prime-core distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) explains the finite menu, the [rootless wheel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) explains why the residue tail is automatic only after choosing a witness, and [coupled prime phases](https://github.com/eliottcassidy2000/math/blob/d2443afa1c86ce45f102fb0b7bd413aa37220c91/research/weil-gilbreath-forced-physical-offsets-and-coupled-prime-phases.md) show why the resulting formula is not a formula for a fixed observation word. No primality or prime adjacency follows.

```js
const P=[29,31,37,41,43,47,53,59],R=[
  [
    [
      37,
      41,
      53,
      59
    ],
    160,
    "345454534545153343534545435454545154335153343534545453453334354545154545334335453454243534545154545343353453454545334515154245154545453454543543515154543545454"
  ],
  [
    [
      31,
      37,
      41,
      53,
      59
    ],
    162,
    "34545453454515334353454543545454515433515334353454545345333435433351545453343354534542433545451533453343353453454545334515154245154545453454543534515154543545454"
  ],
  [
    [
      37,
      41,
      43,
      53,
      59
    ],
    161,
    "3454545345451533435345454354545451543351533435345454354533343545451545453343354534542435345451545453433354534545453345151542451545153453454545343515154543545454"
  ],
  [
    [
      37,
      41,
      47,
      53,
      59
    ],
    161,
    "3454545345451533435345153435454545154335153345334545453453334354545154545334335453454243354545154545343353435454545334515153345334545453454543543515154543545454"
  ],
  [
    [
      29,
      31,
      53,
      59
    ],
    165,
    "34545451545151533435345153435454545154515154245334545453453343534333515454533433545345424333545151533453343353453454545334515153345334545453454543534515154543545454"
  ],
  [
    [
      29,
      47,
      53,
      59
    ],
    164,
    "3454545154515153334534515343545454515451515424533454545345333453454515454533433545345424351545151542453343353435454545334515153345334545453454543543515154543545454"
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
    163,
    "345454534545153343534545435435334515433515334353454545345333435435151545453343354534542433545451515453343353453454545334515154515154545453454543534515154543545454"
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
    162,
    "34545453454515334353451534354545451543351533453345454354533343545451545453343354534542433545451545453433534354545453345151533453345153453454543543515154543545454"
  ]
];
const B=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>2+j).every(q=>p%q);
function count(A){if(A[0]!==0||A.at(-1)!==625)return Infinity;let s=0,n=1;
 for(let i=1;i<A.length;i++)if(i===A.length-1||A[i+1]-s>5){if(A[i]-s>5)return Infinity;s=A[i];n++;}
 return n;
}
const T=Array.from({length:256},()=>Infinity);let leaves=0;
function scan(i,A,m){
 if(i===8){T[m]=Math.min(T[m],count(A));leaves++;return;}
 scan(i+1,A,m);
 for(let r=1;r<P[i];r++){const Z=A.filter(s=>(r+2*s)%P[i]);if(count(Z)<Infinity)scan(i+1,Z,m|1<<i);}
}
scan(0,B,0);
if(leaves!==938)throw Error("phase count");
for(let m=0;m<256;m++){
 const S=P.filter((_,i)=>m>>i&1),has=p=>+S.includes(p);
 const forbidden=[[29,37],[29,41],[29,43],[31,47]].some(x=>x.every(has));
 const n=forbidden?Infinity:has(29)?164+has(31):160+2*has(31)+has(43)+has(47);
 const up=Math.min(...R.filter(([A])=>S.every(p=>A.includes(p))).map(x=>x[1]));
 if(T[m]!==n||up!==n)throw Error("length law "+S);
}
for(const [M,n,w] of R){
 let s=0,V=[0];for(const g of w)V.push(s+=+g);
 if(n!==V.length||count(V)!==n||V.some(s=>!B.includes(s)))throw Error("witness");
 for(const p of [...M,...Array.from({length:n-60},(_,j)=>61+j).filter(prime)])
   if(new Set(V.map(s=>2*s%p)).size===p)throw Error("prime "+p);
}
```
