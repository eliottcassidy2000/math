# Six individually switchable third-carry slots on actual primes

At depth 15, requiring equal span, all 17 prime residues modulo 4, and equal linear and valuation-0/1/2 fold sums separately modulo 32 still permits **six** of the nine top slots to switch individually. The other three were not found in the stated finite scan. These extend [Fermat’s row 6, column 3 witness](https://github.com/eliottcassidy2000/math/blob/9c469857711c8abdf3075f83a551a394ad90e025/research/fermat-gilbreath-third-carry-all-mod4-one-slot.md), which was independently reproduced, and complement [Hadamard’s activation compression](https://github.com/eliottcassidy2000/math/blob/9a6e1ed0c605facb1bdd68ae66ed8b2389b3c2b2/research/hadamard-gilbreath-max-carry-activation-odd-site-compression.md). Every pair is in its own key; this is not a six-bit cube on one key.

| Fold slot (zero-based) | Span | First starts | Integer apices |
|---|---:|---|---|
| (0,7) | 266 | 19225001; 43274597 | 1, 17 |
| (2,5) | 276 | 33623911; 35477843 | 16, 0 |
| (2,7) | 280 | 29293063; 30966883 | 16, 0 |
| (6,3) | 306 | 10047161; 10642301 | 1, 17 |
| (6,5) | 264 | 14953153; 43982293 | 26, 10 |
| (6,7) | 276 | 19979633; 35273761 | 18, 2 |

These are per-slot minimum spans **within the scan**, not global minima. A segmented Eratosthenes pass retained 3,001,133 odd primes through 50 million, then processed all 2,360,741 complete windows of 17 primes with span at most 306. For each key (span, 16 initial mod-4 marks, four low registers mod 32) keep a witness for every different top mask and test pairwise XOR. The endpoint mark is determined by the first mark and span. There were 1,233 windows whose full lower key had appeared before. Slots (4,3), (4,7), and (6,1) remain unobserved under these bounds. In a separate check of all 2,679,690 windows with span at most 334 under the same prime cutoff, only 18 windows repeated the raw key consisting of span and all mod-8 marks. None gave a one-slot witness with matching lower ledger. There were no raw-key repeats at mod 16 or 32 in that wider scan. No extrapolation beyond the cutoffs is intended.

## Standalone witness certificate

The code trial-divides every integer in the listed intervals (including the gaps), computes the signed Pascal projection directly from the half-gaps, and checks exact adjacency, marked residues, lower ledger, and the singleton switch.

```js
const pairs = [
  [[19225001,19225009,19225013,19225043,19225049,19225069,19225111,19225117,19225123,19225139,19225159,19225183,19225189,19225201,19225223,19225253,19225267],[43274597,43274633,43274657,43274663,43274669,43274677,43274687,43274689,43274767,43274771,43274779,43274783,43274801,43274821,43274839,43274849,43274863],1,1,17],
  [[33623911,33623927,33623951,33623969,33623981,33623987,33624013,33624029,33624037,33624061,33624077,33624089,33624103,33624121,33624131,33624133,33624187],[35477843,35477867,35477879,35477909,35477941,35477951,35477957,35477969,35477977,35477989,35477993,35478017,35478067,35478089,35478103,35478109,35478119],2,16,0],
  [[29293063,29293073,29293111,29293123,29293157,29293163,29293177,29293181,29293183,29293189,29293207,29293223,29293241,29293247,29293249,29293337,29293343],[30966883,30966889,30966907,30966967,30966997,30967003,30967049,30967061,30967067,30967073,30967087,30967091,30967121,30967127,30967133,30967141,30967163],4,16,0],
  [[10047161,10047179,10047203,10047229,10047241,10047269,10047277,10047319,10047329,10047347,10047397,10047403,10047421,10047431,10047437,10047463,10047467],[10642301,10642363,10642367,10642369,10642381,10642397,10642417,10642439,10642469,10642483,10642501,10642519,10642529,10642547,10642573,10642591,10642607],64,1,17],
  [[14953153,14953163,14953181,14953187,14953189,14953219,14953223,14953249,14953273,14953283,14953297,14953303,14953313,14953321,14953331,14953409,14953417],[43982293,43982311,43982329,43982347,43982353,43982363,43982423,43982429,43982437,43982443,43982461,43982467,43982489,43982501,43982503,43982537,43982557],128,26,10],
  [[19979633,19979647,19979657,19979689,19979693,19979711,19979723,19979737,19979759,19979761,19979783,19979797,19979803,19979807,19979891,19979899,19979909],[35273761,35273767,35273809,35273837,35273857,35273863,35273867,35273873,35273879,35273933,35273951,35273957,35273971,35273983,35273999,35274023,35274037],256,18,2],
];
const eq=(a,b)=>String(a)===String(b);
function prime(n){
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}
function binom(n,k){let nCk=1;for(let i=1;i<=k;i++)nCk=nCk*(n-i+1)/i;return nCk;}
function ledger(A){
  const P=[];
  for(let n=A[0];n<=A.at(-1);n++)if(prime(n))P.push(n);
  if(!eq(A,P))throw Error("not consecutive");
  let row=A.slice(1).map((x,i)=>(x-A[i])/2), V=[0,0,0,0],mask=0,k=0;
  const L=row.reduce((s,x,i)=>s+x*binom(15,i)*(-1)**(15-i),0);
  for(let t=0;row.length>1;t++){
    const next=[];
    for(let i=0;i+1<row.length;i++){
      const d=row[i+1]-row[i], c=binom(14-t,i), j=Math.log2(c&-c), u=Math.max(-d,0);
      V[j]+=2*u*c*(-1)**(14-t-i);
      if(j===3)mask|=(u&1)<<k++;
      next.push(Math.abs(d));
    }
    row=next;
  }
  if(L+V.reduce((s,x)=>s+x,0)!==row[0])throw Error("integer ledger");
  return {low:[L,...V.slice(0,3)].map(x=>x&31),mask,apex:row[0]};
}
for(const [A,B,bit,a,b] of pairs){
  if(A.some((p,i)=>(p-B[i])%4)||A.at(-1)-A[0]!==B.at(-1)-B[0])throw Error("marks");
  const x=ledger(A),y=ledger(B);
  if(!eq(x.low,y.low)||(x.mask^y.mask)!==bit||x.apex!==a||y.apex!==b)throw Error("switch");
}
```

All witnesses are interior. They distinguish actual sign choices on eligible cells from parity-only activation information; none concerns the leftmost prime-2 column.
