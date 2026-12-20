# The third target in the independently translated 240-phase obstinate pair

[Erdős's construction](https://github.com/eliottcassidy2000/math/blob/48ef4186e3bb8f9622676e01ad9d78bab9cd7c99/research/erdos-brier240-twin-obstinate-gluing.md) glues the exclusive plus and minus banks at N and N+2. [Hadamard](https://github.com/eliottcassidy2000/math/blob/8e8ac19076a7263e4f64940adb678860660d2e18/research/hadamard-brier240-obstinate-pairs-every-even-gap.md) allows separate exponent origins. Can the unused period-240 primes then add a third adjacent odd target without disturbing either certificate?

**Sharp scoped answer.** Across all 24 templates in that construction, all compatible translations of the two origins, and every choice of residues for the two unused primes in [the full period-240 bank](https://github.com/eliottcassidy2000/math/blob/4d22ce18b3ec2628804d0fa02b4af55cded41402/research/shannon-brier240-global-eighteen-guard-optimum.md), at least **46** exponent phases at N−2 and **59** at N+4 remain unguarded. Both minima are attained separately. These are deficits in a specific bank and ordering, not prime representations, a result for reversed or otherwise reconfigured banks, or a general impossibility for triples.

The first bank uses N≡2^(phase+x); the second uses N+2≡2^(phase+y). The only shared prime is 3, forcing x,y both even for gap two. Each template therefore has 120·24 possible origin pairs. For target N+t each already fixed prime sees its prescribed residue plus t (first bank) or t−2 (second bank), including zero at 3. A residue in the doubling subgroup hits exactly one phase modulo the order; others hit none. Of the two free primes, one has order 40 and the other order D=80 or 240. The two extra phase sets are disjoint if their phases disagree modulo 40 and nested otherwise. Thus, writing C and E for the hole histograms, the extra hits are C[r]+E[j] if j≠r mod 40 and C[r] otherwise. For finding the maximum, it suffices for each j to use the best r other than j mod 40: any nested contribution C[r] is matched or exceeded by coupling the same r to a different j. This is the same marked-seam principle as the [toroidal overlap audit](https://github.com/eliottcassidy2000/math/blob/31716f21c34cec6ef8462266261c9ee6f7f1221d/research/hardy-mondrian-torus-petersen-riesel-marked-covers.md); two cut registers need their shared coordinate, not just sizes.

## Exact replay (JavaScript)
```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const bank=[...A.map(g=>g.slice(0,2)),[61681,40],...B];
const ok=(a,s,e)=>a.some(g=>e%g[1]===g[2+s]);
const cells=Array.from({length:480},(_,i)=>[i%240,i>=240?1:0]);
const F=cells.filter(([e,s])=>!ok(A,s,e));
const X=[];
for (const omit of B) {
  const L=B.filter(g=>g!==omit).map(([p,d])=>Array.from({length:d},(_,r)=>[p,d,r,(r+d/2)%d]).filter(g=>F.some(([e,s])=>ok([g],s,e))));
  function go(i,a,f) {
    if(i===L.length){if(!f.length)X.push(a);return}
    for(const g of L[i])go(i+1,[...a,g],f.filter(([e,s])=>!ok([g],s,e)));
  }
  go(0,A,F);
}
const check=x=>{if(!x)throw Error("assertion")};
check(X.length===24);
const mod=(a,p)=>(a%p+p)%p;
for(const [t,goal,ways] of [[-2,46,64],[4,59,32]]){
 let best=240,co=0,n=0;
 for(const a of X) {
  const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
  for(let j=0;j<2;j++)check(cells.every(([e,s])=>s!==1-j||ok(sub[j],s,e)));
  check(sub[0].length===13&&sub[1].length===7&&sub[0].filter(g=>sub[1].includes(g)).map(g=>g[0]).join()==="3");
  const free=bank.filter(([q])=>!a.some(g=>g[0]===q)).map(g=>g[1]).sort((a,b)=>a-b);
  const D=free[1]; check(free[0]===40&&(D===80||D===240));
  const M=sub.map((rows,j)=>Array.from({length:j?48:240},(_,s)=>{
    const z=new Uint8Array(240);
    for(const g of rows){
      const p=BigInt(g[0]),d=g[1],q=mod((1n<<BigInt((g[3-j]+s)%d))+BigInt(t-2*j),p);
      for(let r=0,v=1n;r<d;r++,v=v*2n%p)if(v===q){for(let e=r;e<240;e+=d)z[e]=1;break}
    }return z;
  }));
  for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
    n++;
    const C=new Uint8Array(40),E=new Uint8Array(D);let raw=0;
    for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e])){raw++;C[e%40]++;E[e%D]++}
    const R=Array.from({length:40},(_,i)=>i).sort((r,s)=>C[s]-C[r]);
    let extra=0;
    for(let j=0;j<D;j++)extra=Math.max(extra,E[j]+C[R[j%40===R[0]?1:0]]);
    const v=raw-extra;
    if(v<best){best=v;co=0} if(v===best)co++;
  }
 }
 check(n===69120&&best===goal&&co===ways);
 console.log({t,n,best,co});
}
```

One template attaining both separate minima omits the order-80 guard from the 19-row pair bank and uses new minus phases (257:7,97:15,673:47,394783681:78,46908728641:198). For t=−2 use (x,y)=(10,16), leaving 52 holes before adding free 40/80 phases (9,4), which cover six. For t=4 use (40,12), leaving 65 holes before adding (7,5), also covering six.

The next useful test is a third bank with a genuinely new clock or a reallocation of already used primes, not another translation of this pair. In particular a congruence failure here does not say that any unguarded difference actually is prime.
