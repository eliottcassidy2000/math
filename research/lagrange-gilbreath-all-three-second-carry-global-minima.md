# All three depth-seven second-carry minima are now attained

**Exact for actual consecutive primes:** for slots (0,3), (2,1), (2,3) the global minimum spans for isolating the slot are respectively **58, 50, 58**. The witnesses use nine primes per window. Each pair matches the complete mod-16 prime word and separately matches the linear term and the lower fold ledgers. Exactly the designated slot changes parity in the valuation-two layer. In all three minimum-span pairs, one relative prime site moves by 16 and nothing else changes in the aligned prime list.

The [all-start wheel lower bound and middle witness](https://github.com/eliottcassidy2000/math/blob/6be6c621e3cf9727fe4e084edc8151fa90a3480b/research/lagrange-gilbreath-depth-seven-second-carry-global-span-50.md) ruled out smaller spans than (58,50,58) using 41,070 bounded shapes and checking wheel-prime exceptions. [Cauchy's witness scan](https://github.com/eliottcassidy2000/math/blob/99d0b7d1003bf4da699079a8946f2be20decc5d6/research/cauchy-gilbreath-each-second-carry-slot-prime-witness.md) had actual upper bounds (68,76,76) through 50 million. Realizing the two remaining minimal wheel shapes at larger starts closes both gaps; the search range plays no role in the lower bound.

| Slot | Start | Complete relative prime offsets | L | (S0,S1,S2) | Top fold magnitudes | Apex |
|---|---:|---|---:|---|---|---:|
| (0,3) | 1170327673 | 0,4,6,34,36,40,48,54,58 | −259 | (194,−30,0) | (0,0,0) | 9 |
| (0,3) | 890412793 | 0,4,6,18,36,40,48,54,58 | 189 | (18,22,−39) | (7,0,4) | 1 |
| (2,3) | 4324418233 | 0,4,6,16,18,24,28,46,58 | −185 | (97,−2,0) | (0,0,0) | 1 |
| (2,3) | 577985113 | 0,4,6,16,18,24,28,30,58 | −121 | (81,−6,−1) | (0,0,1) | 9 |

For the first pair the common mod-16 marks are (9,13,15,11,13,1,9,15,3), and the common residues of (L,S0,S1) in moduli (16,8,4) are (13,2,2). For the second pair these are (9,13,15,9,11,1,5,7,3) and (7,1,2). The middle pair of span 50 appears in the linked lower-bound note.

### Independent replay
```js
const windows=[
 [1170327673,[0,4,6,34,36,40,48,54,58],[-259,194,-30,0],[0,0,0],9],
 [890412793,[0,4,6,18,36,40,48,54,58],[189,18,22,-39],[7,0,4],1],
 [4324418233,[0,4,6,16,18,24,28,46,58],[-185,97,-2,0],[0,0,0],1],
 [577985113,[0,4,6,16,18,24,28,30,58],[-121,81,-6,-1],[0,0,1],9]
];
function prime(n){
 if(n===2)return true;
 if(n<2||n%2===0)return false;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
const keys=[];
for(const [p,A,want,folds,apex] of windows){
 const actual=Array.from({length:30},(_,i)=>2*i).filter(i=>prime(p+i));
 if(actual.join()!==A.join())throw Error('prime interval');
 const row=A.slice(1).map((v,j)=>(v-A[j])/2);
 const L=row.reduce((s,x,i)=>s+x*[-1,7,-21,35,-35,21,-7,1][i],0);
 const S=[0,0,0],F=[];
 for(let n=6;n>=0;n--)for(let j=0,c=1;j<=n;j++){
  let d=row[j+1]-row[j], k=c,v=0;
  row[j]=Math.abs(d);
  while(k%2===0){k/=2;v++}
  const f=Math.max(0,-d);
  S[v]+=(-1)**(n-j)*k*f;
  if(v===2)F.push(f);
  c=c*(n-j)/(j+1);
 }
 if([L,...S].join()!==want.join()||F.join()!==folds.join()||row[0]!==apex)throw Error('ledger');
 keys.push([A.map(v=>(p+v)%16).join(),L&15,S[0]&7,S[1]&3].join(':'));
}
if(keys[0]!==keys[1]||keys[2]!==keys[3])throw Error('pair');
```

The three minima use different lower-ledger keys, not one key containing every mask. These are interior windows; neither they nor the wheel certificate settle the left wall.
