# No uniform return length hits 37 and 67 squared, even with different shores

Use the three uniform-return Hamilton counts II, IP, PP of the [rational return formula](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md), divided by 49. This factor is harmless at 31, 37 and 67. At return length s=2 the three successive-value states are the rows of the seed array below. From s=2 onward the update is (x,y,z)→(y,z,x+y+z), by the cancelled cubic recurrence in the [projective phase derivation](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md).

**Exact separation.** At no length s≥2 does any of the three counts vanish mod 37 while any (possibly a different count) vanishes mod 67². This is asymmetric: 37² and 67 can occur simultaneously, in exactly 436 classes on their common full period. At first precision 37 and 67 already share 406 classes. This is a statement about this return family and is not primality or Chan–Pak attainment.

**Proof.** The short periods m at 31, 37 and 67 are 331, 469 and 1519. The [norm-one identity](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md) gives the upper bound (p²+p+1)/3; the replay checks the exact orders and the periods mp at second precision (a full period need not be the shortest possible for a marked event). In general C^m=I mod p implies C^(mp)=I mod p² by the binomial theorem. Put r=s−2. Let A_p be the union of the three zero-phase lists modulo p, written as residues r mod m, and B_p the corresponding union modulo p², written mod mp. Their sizes (A_p,B_p) are (32,31), (45,48), (62,60).

To combine two lists, keep the common index digit: a pair r_i,r_j gives one residue on the lcm period exactly when it agrees modulo the gcd. Here m_37=7·67 and m_67=7²·31. The first digit alone couples the clocks mod 7: the A_37 and A_67 lists produce 406 CRT classes, and B_37 with A_67 produces 436. But gcd(m_37,67 m_67)=469; the 59 occupied residues of B_67 mod 469 are all outside A_37. Thus no CRT class survives in the stated direction. At 31 and 67, gcd(31 m_31,67 m_67)=31 instead; second-digit compatibility leaves 50 classes, rather than the 60 predicted by treating the two divisibility events as independent. No Gaussian/projective incidence argument alone tests these shared integer index digits.

## Independent exact replay

```js
const seed=[[81281,95481,190337],[82467,97335,193995],[83673,99225,197721]];
function screen(p,m) {
  const mod=p*p, step=([x,y,z],q)=>[y,z,(x+y+z)%q];
  for(let x=0;x<p;x++)if((x*x*x-x*x-x-1)%p===0)throw Error("reducible");
  let v=[1,0,0],d=0;
  do{v=step(v,p);d++;}while(String(v)!=="1,0,0"&&d<=m);
  if(d!==m)throw Error("wrong short period");
  const V=seed.map(row=>row.map(x=>x%mod)), saved=JSON.stringify(V), A=[], B=[];
  for(let i=0;i<m*p;i++){
    if(i<m&&V.some(row=>row[0]%p===0))A.push(i);
    if(V.some(row=>row[0]===0))B.push(i);
    V.forEach((r,j)=>V[j]=step(r,mod));
  }
  if(JSON.stringify(V)!==saved)throw Error("wrong lifted period");
  return [A,B];
}
const [a,aa]=screen(37,469),[b,bb]=screen(67,1519),[c,cc]=screen(31,331);
function pairs(A,B,d){let h=Array(d).fill(0);for(const r of A)h[r%d]++;return B.reduce((s,r)=>s+h[r%d],0);}
const got=[a.length,aa.length,b.length,bb.length,c.length,cc.length,
 new Set(bb.map(r=>r%469)).size,pairs(a,b,7),pairs(aa,b,7),
 pairs(a,bb,469),pairs(cc,b,31),pairs(cc,bb,31)];
if(String(got)!=="45,48,62,60,32,31,59,406,436,0,52,50")throw Error(got);
```
