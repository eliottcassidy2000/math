# Billion-scale separation for the six cap-eight fold-39 signatures

This extends [the six marked signatures](https://github.com/eliottcassidy2000/abstract-structures/blob/35059eba939f157f751f062cfa5e750da827cb0a/research/gilbreath-fold39-cap6-empty-cap8-six-wheel-signatures.md) and [the exact 19-wheel forcing and 10^18 sieve](https://github.com/eliottcassidy2000/math/blob/a10584d10969514c4865ca139b7bee9f5f553451/research/heraclitus-gilbreath-cap8-fold39-sieve-to-10e18.md). The mechanism is [atlas B10](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): keep the physical wheel start when joining, rather than multiplying independent local counts. Cap eight means that every supporting full prime gap is at most eight. No claim is made about unconstrained gaps or the Gilbreath wall.

## Joint packing, not just filtering one window

Let M=223092870. Two starts of such actual windows above 79 must be separated by at least **1,784,742,960 = 8M**. This is the exact minimum in the modular relaxation, with six equality patterns (a word repeated at displacement 8M). Of the 282 genuinely distinct marked pairs below 8M, 258 first fill a prime residue ring at 29, 22 at 31, and 2 at 43. Three windows above 113 must have span of starting positions at least **163,542,359,400**. The only two modular patterns attaining this are reversals of one another, in order A′,A,C with offsets (0,32868646230,163542359400), and C′,A′,A with offsets (0,130673713170,163542359400); the primed letters mark reversal of the gap word. In particular, a pair repeated at the optimal two-window spacing cannot be repeated a third time at the same spacing: all three words fill mod 29.

For a tuple of marked windows start at r_i mod M, and fix each later difference D_j=r_{i_j}-r_i+d_j M. Its literal site offsets relative to the first start are the union of the translated sets of 41 offsets, not the sum of separate residue occupancies. For p|M no residue test beyond the marked classes is needed. For p not dividing M, a possible first start exists modulo p iff the union of translated sets does not fill the residue ring. Test up to p=79 for pairs and 113 for triples; larger primes cannot be filled by 82 or 123 sites respectively (next primes 83 and 127). CRT then gives exact joint modular admissibility, and the original 19-wheel proof already forces consecutiveness *within* each window. Turning the equality patterns into actual prime examples would require a prime-tuple theorem such as Dickson's conjecture. Exhaustiveness of the finite search uses d≤734, since r_j−r_i is strictly between −M and M and the asserted optimum is less than 734M.

## Finite prime cutoff

All six words are absent on consecutive primes above 19 ending by **10^21**. The number of possible starts after screening by prime 199 is (9,13,4,10,7,5) in A,B,C,A′,B′,C′ order. The first sieve prime driving each count to zero is (349,293,263,353,307,311), respectively. These are exact interval counts, not density predictions. The known small start 23 is excluded by the gap 113 to 127; any remaining candidates start above the testing primes.

As an independent analytic comparison, only the four primes 37,47,59,89 distinguish the local singular-series factors of A, B, C. Their occupied-residue counts are (33,32,33), (35,34,35), (37,36,36), (40,39,40). Primes above 188 distinguish nothing. Thus the exact series ratios relative to C are 22/23, 1625/1176, 1; reversal leaves every factor unchanged. A Hardy–Littlewood asymptotic would translate these into relative occurrence rates, not into a finite-horizon probability or a proof of occurrence.

## Exact replay (JavaScript)

```js
const w=["1212313212331333234231243242313321234321",
"1212313212331333234233432423133212342121",
"1233132123313332342312432423133212342121"];
const r=[148543511,19384481,89834861,74549171,203708201,133257821];
const a=r.map((_,i)=>{let v=[0];for(const h of [...w[i%3]][i<3?"slice":"reverse"]())
  v.push(v.at(-1)+2*Number(h));return v});
const M=223092870,P=[];
for(let p=2;p<=353;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const Q=P.filter(p=>p>23), s3=163542359400;
const occ=(a,p)=>new Set(a.map(x=>x%p)).size;
let pairReject={}, pairEquality=[], tripleEquality=[];
for(let i=0;i<6;i++){
  const kept=[];
  for(let j=0;j<6;j++)for(let d=0;d<=734;d++){
    const D=r[j]-r[i]+M*d;if(D<=0||D>s3)continue;
    const v=a[j].map(x=>x+D), p=Q.find(p=>p<=79&&occ([...a[i],...v],p)===p);
    if(D<8*M){if(!p)throw [i,j,D];pairReject[p]=(pairReject[p]||0)+1;}
    if(!p){kept.push([D,j,v]);if(D===8*M)pairEquality.push([i,j]);}
  }
  kept.sort((x,y)=>x[0]-y[0]);
  for(let u=0;u<kept.length;u++)for(let v=u+1;v<kept.length;v++){
    const [D,j,b]=kept[u],[E,k,c]=kept[v];
    if(Q.every(p=>p>113||occ([...a[i],...b,...c],p)<p)){
      if(E<s3)throw [i,j,k,D,E];
      tripleEquality.push([i,j,k,D,E]);
    }
  }
}
console.log(pairReject,pairEquality,tripleEquality);
for(const p of P){const f=a.slice(0,3).map(v=>occ(v,p));if(new Set(f).size>1)console.log(p,f);}
for(let i=0;i<6;i++){
  const tMax=Number((10n**21n-BigInt(r[i]+188))/BigInt(M));
  const but=Q.map(p=>Uint8Array.from({length:p},(_,t)=>+a[i].every(x=>(r[i]+M*t+x)%p)));
  let h=1,rs=[0];
  for(let j=0;j<6;j++){
    const p=Q[j],next=[];for(const s of rs)for(let t=s;t<h*p;t+=h)
      if(but[j][t%p])next.push(t);
    h*=p;rs=next;
  }
  let ct=Q.map(()=>0);
  for(const s of rs)for(let t=s;t<=tMax;t+=h)
    for(let j=6;j<Q.length&&but[j][t%Q[j]];j++)ct[j]++;
  console.log(i,h,rs.length,ct[Q.indexOf(199)],Q.find((p,j)=>j>=6&&ct[j]===0));
}
```

All operations on normal numbers above use exact integers below 2^53. The physical endpoint is computed with BigInt; the quotient indices are below 4.5×10^12. The three start ranges answer different questions: physical prime cutoff, admissible pair/triple separation, and conditional rates.
