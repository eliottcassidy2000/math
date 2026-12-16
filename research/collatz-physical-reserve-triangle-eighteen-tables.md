# A physical reserve triangle on eighteen of twenty Collatz tables

The [two-lie interval proof](https://github.com/eliottcassidy2000/math/blob/b7ff0b4fb7b816ffc47ea29ff89ccf1aeef22d57/research/polygon-two-lie-adaptive-odd-even-exact-budget.md) only needs three fresh checks forming a triangle. The [T=1373 minus board](https://github.com/eliottcassidy2000/math/blob/bd555e9a396179bd98dc65de32197da9aa2bdcb4/research/collatz-moving-ratio-square-divisor-targets.md) can install three additional literal products at phases **3776, 2944, 1472**. The products are distinct from the fourteen base reads and each fits well inside the same square. On **18 of the 20** named tables, the third bit is exactly the XOR of the first two, and all four allowed patterns appear. Restricting the table states to those eighteen gives a physical three-site reserve. The existing fourteen base reads still distinguish the surviving states with one erroneous read; this does not extend the full fourteen-read bank to two-error correction.

Within the 30 available full price-three phase masks up to 7708, no triple realizes this parity on all twenty tables and eighteen is sharp even when the three phases can be freely chosen. Here “full mask” means the center quotient word in the named strip. This is not a lower bound for other prices, offsets changing the word, or different tables.

The three query pairs at T=1373 are (11690895371,12204564944), (10303839988,10796345912), and (7442012296,7474041718). The excluded zero-based table indices are 8 and 19. With the first two reads denoted x and y one may interpret the three hidden site bits as 0,x,x XOR y. Thus the closing query is a third literal product, not a recomputation from two potentially corrupted responses.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const S=[];
for(let y=1;y<=7708;y++){
 const J=a.flatMap((x,i)=>y%x?[]:[i]);
 if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
 let word=0;for(let i=0;i<10;i++){
  const b=Math.floor(y/a[i])&1;
  word|=b<<i;word|=(b^Number(y%a[i]===0))<<(i+10);
 }
 S.push([y,word]);
}
let best=0;
for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
 let hits=0,Q=new Set();
 for(let h=0;h<20;h++){
  const x=S[i][1]>>h&1,y=S[j][1]>>h&1,z=S[k][1]>>h&1;
  if((x^y)===z){hits++;Q.add(x*2+y);}
 }
 if(Q.size===4&&hits>best)best=hits;
}
if(S.length!==30||best!==18)throw Error('reserve masks');
const v=6144n*1373n+1n,N=v*(2124n*v-895n),R=2124n*v-895n;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(c=>(BigInt(c)*N-mod(BigInt(c)*1229n-4n*1227n,6144n))/4n);
m.push(...m.map(x=>x+12n));
const V=[
 [3776n,11690895371n,12204564944n],
 [2944n,10303839988n,10796345912n],
 [1472n,7442012296n,7474041718n]
].map(([y,x,z])=>{
 if(x<1n||x>z||z>R||x*z!==y*N/4n)throw Error('physical reserve');
 if([3612,4032,5704,6016,6136,6192,7176,7224,7316,7488,7544,7708].includes(Number(y)))throw Error('base query');
 return x*z;
});
let bad=[],ok=new Set();
for(let h=0;h<20;h++){
 const [x,y,z]=V.map(P=>Number(P/m[h]&1n));
 if((x^y)!==z)bad.push(h);else ok.add(x*2+y);
}
if(bad.join()!=='8,19'||ok.size!==4)throw Error('literal closure');
```
