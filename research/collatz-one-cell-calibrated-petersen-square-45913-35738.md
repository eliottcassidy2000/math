# One-cell calibrated Petersen banks below 46,000 wraps

A literal edge parity, complemented by a known **cell-dependent** constant, gives the pure Petersen incidence bit for the broken history at that edge's endpoints and zero for all other tables. One physical cell per edge, no scale advice. The full shared square costs **45,913 wraps on plus and 35,738 on minus**. This improves the [previous single-cell calibrated bounds](https://github.com/eliottcassidy2000/math/blob/72cd41c9bcaaea7a20dcfaff29ce5758d4451dc4/research/collatz-compact-calibrated-single-cell-petersen-bank.md), not the much smaller [paired-cell construction](https://github.com/eliottcassidy2000/math/blob/a8e4b400c4284cd3a87c3b4e60d12d5e1e195d68/research/collatz-petersen-lcm-balanced-square-304-305.md). This is an explicit upper bound, not a search optimality claim.

Choose coefficients from 298 through 308 (ten per rail, given below). Set M=UV, U≡1 mod 1536, V≡1 on plus and −1 on minus. The smaller order at a is aM−d, where d=a−297 on plus and d=309−a on minus. Thus 1≤d≤11 and the orders belong to the actual distance-12 merger progressions. For an edge choose a product QM. The exact selected quotients are Q/a on the smaller and Q/a−1 on the larger. Outsiders never divide Q and both their quotients stabilize at floor(Q/a). The code checks that both endpoint quotients Q/a have the same parity p, and that every outsider's quotient parity is p XOR 1 on plus or p on minus. This is precisely the common intact parity (upper on plus, lower on minus). Correcting by product parity and the known row constant therefore realizes the same incidence bank on all twenty physical tables.

There are three independent savings: use the least common multiple as the search step; allow either endpoint quotient parity, complementing the row accordingly; and assign the near-consecutive coefficients and the final product factors differently on the two rails. The multipliers need only pass quotient-parity constraints, not prescribed outsider residues.

For Q=f·g read (fU,gV). Take U=1536 t h+1 and V=1536·1000h+v, where t=1134 or 1448 and v=1 or 1535 respectively. Let h tend to infinity. The limiting square bound R²/min(m) is the maximum of f²t/1000 and g²1000/t over all edges, divided by 298. The inequalities verified below are strict. All factors are valid cell coordinates for large h and the fifteen different Q give distinct products.

```js
const E=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
const data=[
 [
  0,
  45913,
  1134,
  [
   298,
   301,
   299,
   302,
   305,
   306,
   308,
   303,
   304,
   300
  ],
  [
   10763760,
   1459008,
   9086364,
   10439884,
   10436272,
   9690912,
   9029800,
   13680147,
   8362800,
   8842560,
   10649728,
   10976832,
   11088580,
   11236200,
   10510500
  ],
  [
   3129,
   1088,
   2828,
   2668,
   3152,
   2926,
   2990,
   3473,
   2760,
   2928,
   2869,
   3009,
   2980,
   3070,
   3003
  ]
 ],
 [
  1,
  35738,
  1448,
  [
   298,
   299,
   301,
   302,
   300,
   306,
   303,
   308,
   304,
   307
  ],
  [
   178204,
   10076274,
   10650024,
   9269897,
   6975969,
   184224,
   181804,
   2172016,
   189112,
   9331800,
   9456224,
   186048,
   9208200,
   9210000,
   6976575
  ],
  [
   299,
   2601,
   2712,
   2369,
   2121,
   404,
   302,
   1232,
   308,
   2575,
   2416,
   342,
   2472,
   2500,
   2525
  ]
 ]
];
for(const [rail,W,t,A,Q,F] of data){
 if(new Set(Q).size!==15||new Set(A).size!==10||Math.min(...A)!==298)throw Error("bank");
 for(let k=0;k<15;k++){
   const p=Q[k],f=F[k],g=p/f,[i,j]=E[k],x=p/A[i],y=p/A[j];
   if(!Number.isInteger(g)||!Number.isInteger(x)||!Number.isInteger(y)||(x-y)%2)
     throw Error("factor or endpoints");
   if(f*f*t>=(W+1)*298*1000||g*g*1000>=(W+1)*298*t)
     throw Error("square cap");
   for(let l=0;l<10;l++)if(l!==i&&l!==j){
     if(p%A[l]===0||(Math.floor(p/A[l])&1)!==((x&1)^(1-rail)))
       throw Error("contaminated parity");
   }
 }
}
```
