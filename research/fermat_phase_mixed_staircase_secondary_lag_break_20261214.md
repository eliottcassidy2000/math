# The mixed Fermat deletion staircase first breaks at rung 25 or 26

**Fixed physical mixed-prime quotient bank; all small-prime slots are kept.** Write the desired minimum distance as 136802 − 5k, so the capacity of each of the 64 lag-28 pairs is 5k. Count all omitted large slots, including the free slot 0. Then:

* For every k from 1 through 24 the maximum is exactly **16k+1**. The constructions extend [Lagrange's complementary-packet staircase](https://github.com/eliottcassidy2000/math/blob/ee066d2024c2f65f46b62f22479aa2302bd8df0c/research/fermat_phase_complementary_rotation_packet_deletion_staircase_20261214.md), adding rungs 16–24; even rungs can be used with one permanent erasure. At rung 24 the 385 omissions allow 68,340 wrong replies plus one erasure.
* For every k≥26 at which one asks for 16k+1 omissions, the counting upper bound is unattainable. At k=26 in particular at most **416**, not 417, large slots can be omitted.
* Rung 25, at 68,338 wrong replies without erasures, is not decided here.

## The construction and the obstruction use the same data

The 64 lag-28 edges can have identical small-prime answers, so their capacity is precisely 5k. Every nonzero raw slot spends at least 20, which gives the upper bound. At equality, each of the 16k nonzero omissions must have lag-28 cost exactly 20. There are exactly 896 such slots. Each of the fourteen complete rotation orbits consists of 64 slots and pays 20 per edge. A complementary pair of step-eight packets consists of sixteen slots, pays 5 per edge, and can fill the remainder modulo four. Choose complete orbits and complementary packet pairs *jointly*, since otherwise they can reuse slots or leave too little room at another lag. The witnesses below were checked at every lag, using the small-bank 1211 guarantee only between different modulo-four residues.

For the upper bound at the break, lag 8 and lag 12 also allow **identical** small-prime answers, using a common small phase and different quotients. Their full large-bank distances are 136848 and 136892. For a physical omission of lag-28 cost 20 assign the secondary cost (3w_8+w_{12}), where (w_h) counts the named edges it separates at lag h. At rung 26, the 416 cheapest among the whole minimum-weight inventory already consume **48000** secondary units; the two edge capacities provide only (64(3(46+130)+(90+130))=47872). This excludes any selection, not just packets. In later rungs the next sixteen cheapest slots cost at least sixteen times the 416th cost, which exceeds the budget increase 1280. Past 896 slots there simply are not enough minimum-weight choices. This establishes the permanent break without asserting the exact replacement optimum.

For the mixed bank and the 1211 minimum see [the mixed-prime critical-cycle proof](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md). This is quotient recovery near maximal error, not full mixed phase recovery or a primality claim.

## Replay

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}

const dk=[0];for(let h=1,q=4;h<=32;h++,q=4*q%p){let s=0;for(let x=0,z=0;x<p;x++,z=(z+q)%p)s+=R[x]^R[z];dk.push(s);}
const L=[[257,3500],[1028,14000],[4112,56000],[16448,224000],[65792,73469],[263168,19699],[230141,78796],[98033,875],[3297,209100],[13188,13735],[52752,54940],[211008,219760],[21501,56509],[86004,226036],[69839,81613]];
const recipes={
 "16": {
  "o": [
   257,
   431,
   597,
   875
  ],
  "ps": []
 },
 "17": {
  "o": [
   431,
   597,
   1187,
   3297
  ],
  "ps": [
   [
    257,
    3500
   ]
  ]
 },
 "18": {
  "o": [
   431,
   597,
   1187,
   3641
  ],
  "ps": [
   [
    257,
    3500
   ],
   [
    38971,
    21501
   ]
  ]
 },
 "19": {
  "o": [
   431,
   597,
   1187,
   3641
  ],
  "ps": [
   [
    257,
    3500
   ],
   [
    38971,
    21501
   ],
   [
    875,
    52273
   ]
  ]
 },
 "20": {
  "o": [
   257,
   431,
   597,
   875,
   1187
  ],
  "ps": []
 },
 "21": {
  "o": [
   431,
   597,
   1187,
   3641,
   4070
  ],
  "ps": [
   [
    257,
    3500
   ]
  ]
 },
 "22": {
  "o": [
   431,
   597,
   1187,
   3641,
   4070
  ],
  "ps": [
   [
    257,
    3500
   ],
   [
    38971,
    21501
   ]
  ]
 },
 "23": {
  "o": [
   431,
   597,
   1187,
   3641,
   4070
  ],
  "ps": [
   [
    257,
    3500
   ],
   [
    38971,
    21501
   ],
   [
    875,
    52273
   ]
  ]
 },
 "24": {
  "o": [
   257,
   431,
   597,
   1187,
   3641,
   4070
  ],
  "ps": []
 }
};
for(let k=1;k<=24;k++){
 const {o,ps}=recipes[k]??{o:[],ps:L.slice(0,k)};
 const S=o.flatMap(x=>packet(x,1)).concat(ps.flatMap(X=>X.flatMap(x=>packet(x,8))));
 if(new Set(S).size!==16*k||S.length!==16*k||S.some(x=>old.has(x)))throw Error("distinct slots");
 const A=S.map(bit);let min=p;
 for(let h=1;h<=32;h++)for(let j=0;j<64;j++){
  let d=dk[h]+(h%4?1211:0);
  for(const v of A)d-=v[j]^v[(j+h)%64];
  min=Math.min(min,d);
 }
 if(min!==136802-5*k)throw Error("distance "+k+" "+min);
}
const minimum=[],hist={};
for(let k=1;k<p;k++){
 const b=bit(k), w=h=>b.reduce((s,v,j)=>s+(v^b[(j+h)%64]),0),d=w(28);
 if(d<20)throw Error("lag-28 positive cut");
 if(d===20){const c=3*w(8)+w(12);minimum.push(c);hist[c]=(hist[c]??0)+1;}
}
minimum.sort((a,b)=>a-b);
const cost=minimum.slice(0,416).reduce((a,b)=>a+b,0);
const cap=64*(3*(dk[8]-dk[28]+130)+dk[12]-dk[28]+130);
if(minimum.length!==896||cost!==48000||cap!==47872||minimum[415]*16<=1280)throw Error("weighted obstruction");
console.log({exactK:"1..24",openK:25,noSaturationK:"26 and later",cost,cap,nextCostPerSlotAtLeast:minimum[415],hist});
```

## Archive crossings

- [Catalan clocks on the two signed Collatz sheets](https://github.com/eliottcassidy2000/math/blob/115a6e16243fa5fb85664b4d6e1061e9f87b212b/05-knowledge/results/collatz_mod6_20260922_lead_reflection.md)
- [Paley-pencil integral and ramified Smith factors](https://github.com/eliottcassidy2000/math/blob/4ff64c524c0fbd5813f1679ff1a2a4e77c1b311c/05-knowledge/results/overnight_rank_return_20261029/PALEY_PENCIL.md)
- [Chan–Pak signed tape cancellation with four consecutive odd outputs](https://github.com/eliottcassidy2000/math/blob/fe62776bc14e88dbd58fcfe3dd11f478797a46ca/05-knowledge/results/chanpak_signed_motion_20261115/signed_bezout.md)
