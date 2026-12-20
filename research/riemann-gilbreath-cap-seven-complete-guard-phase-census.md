# Count the adjacency guards, not just the first one

Starting from the [twelve admissible cap-seven nine-transition words](https://github.com/eliottcassidy2000/math/blob/3feae4688be214d1690e5ca62de678b0bd87ce4d/research/nemenyi-gilbreath-cap-seven-nine-residue-guard-frontier.md), this census counts *all* complete guard phases through the given cutoff. The denominator is the number of phases in which none of the marked offsets hits a wheel prime. Hence their ratio is an exact conditional measure on the finite wheel, not a probability assertion for actual primes.

The shape that actually hits, 765154515673, has 96 complete phases through 37 out of 273,600,000 marked-safe phases, exactly one in 2,850,000. Another shape with the same cutoff, its reversal, has the same counts. The span-90 shape 724272427242 has 110,478 out of 83,980,800 through the same prime, more than 3,700 times as large a conditional proportion. Among the three distinct reversal-pairs with cutoff 31, the numerators at cutoff 31 are 1, 4, and 52. The smallest feasible prime therefore does not determine how many phases realize the guard.

Each cell is complete/marked-safe:

Word | 23 | 29 | 31 | 37 | 41 | 43 | 47 | 53
--- | --- | --- | --- | --- | --- | --- | --- | ---
376515451545 | 0/5544 | 0/94248 | 1/1790712 | 177/44767800 | 17600/1298266200 | 1075796/40246252200 | 71478129/1368372574800 | 4703889438/54734902992000
376515451567 | 0/36000 | 0/576000 | 0/10944000 | 96/273600000 | 10151/7660800000 | 797141/229824000000 | 59588878/7814016000000 | 4514193882/312560640000000
765154515451 | 0/2880 | 0/48960 | 4/930240 | 351/22325760 | 28841/647447040 | 1724659/20070858240 | 100983748/682409180160 | 6215493376/27296367206400
765154515673 | 0/36000 | 0/576000 | 0/10944000 | 96/273600000 | 10151/7660800000 | 797141/229824000000 | 59588878/7814016000000 | 4514193882/312560640000000
651545154515 | 0/4200 | 0/71400 | 52/1356600 | 4406/32558400 | 249244/976752000 | 12968280/29302560000 | 697708336/1025589600000 | 39479048904/41023584000000
515451545156 | 0/4200 | 0/71400 | 52/1356600 | 4406/32558400 | 249244/976752000 | 12968280/29302560000 | 697708336/1025589600000 | 39479048904/41023584000000
154515451567 | 0/2880 | 0/48960 | 4/930240 | 351/22325760 | 28841/647447040 | 1724659/20070858240 | 100983748/682409180160 | 6215493376/27296367206400
545154515673 | 0/5544 | 0/94248 | 1/1790712 | 177/44767800 | 17600/1298266200 | 1075796/40246252200 | 71478129/1368372574800 | 4703889438/54734902992000
724272427242 | 2/11664 | 69/186624 | 2664/3359232 | 110478/83980800 | 4553506/2351462400 | 201005126/72895334400 | 9224934748/2478441369600 | 469222791776/99137654784000
724272427246 | 0/10692 | 5/171072 | 202/3079296 | 10760/76982400 | 554467/2155507200 | 27980129/66820723200 | 1431864364/2271904588800 | 79404347384/90876183552000
242724272427 | 2/11664 | 69/186624 | 2664/3359232 | 110478/83980800 | 4553506/2351462400 | 201005126/72895334400 | 9224934748/2478441369600 | 469222791776/99137654784000
642724272427 | 0/10692 | 5/171072 | 202/3079296 | 10760/76982400 | 554467/2155507200 | 27980129/66820723200 | 1431864364/2271904588800 | 79404347384/90876183552000

## Replay

For each prime p make the residue masks on the omitted offsets, omitting any residue that contains a mark. Include the empty mask and combine equal masks with multiplicity; ignoring this multiplicity would count covers, not phase tuples. The state U consists of uncovered offsets. For banks i,...,s, the exact recurrence is C(i,U)=sum over masks m of multiplicity(m) C(i+1,U\\m). When U is empty use the product of remaining marked-safe counts. If U contains a site outside the union of all remaining masks, return zero. The following code evaluates any table cell:

```js
function guardCount(word, cutoff) {
  const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=cutoff);
  const z=[0]; for (const a of word) z.push(z.at(-1)+2*Number(a));
  const h=[]; for(let j=2;j<z.at(-1);j+=2) if(!z.includes(j)) h.push(j);
  const bank=P.map(p=>{
    const M=new Map(); let n=0;
    for(let a=0;a<p;a++) if(!z.some(x=>x%p===a)){
      const m=h.reduce((u,x,i)=>x%p===a?u|(1n<<BigInt(i)):u,0n);
      M.set(m,(M.get(m)||0n)+1n); n++;
    }
    return [n,[...M]];
  }).sort((a,b)=>a[1].length-b[1].length);
  const s=bank.length, tail=[], D=[], memo=bank.map(()=>new Map());
  tail[s]=0n; D[s]=1n;
  for(let i=s-1;i>=0;i--){
    tail[i]=bank[i][1].reduce((u,[m])=>u|m,tail[i+1]);
    D[i]=D[i+1]*BigInt(bank[i][0]);
  }
  function go(i,u){
    if(!u) return D[i];
    if((u&tail[i])!==u) return 0n;
    if(memo[i].has(u)) return memo[i].get(u);
    let n=0n;
    for(const [m,f] of bank[i][1]) n+=f*go(i+1,u&~m);
    memo[i].set(u,n); return n;
  }
  return [go(0,(1n<<BigInt(h.length))-1n),D[0]];
}
```

For cutoffs in the table, parity is fixed and no further local obstruction can arise above a cutoff merely from the 13 marked offsets. A complete phase is consequently an exact adjacency certificate conditional on a later marked-tuple prime hit in that progression. No such hit is claimed.
