# Smallest CRT period for the sharp depth-30 Gilbreath guard

The [six-prime guard theorem](https://github.com/eliottcassidy2000/math/commit/d666d8b56e7a62b310c4cfa52b4e324e08439774) showed that six additional guard primes are necessary and sufficient after the forced screens through 19, and that the least possible largest guard is 47. Optimize a third resource now: **the product of the selected guard primes**, which is the spacing of the resulting arithmetic progression up to the fixed primorial.

The exact minimum product is **1,713,316,897**. Precisely three charts per orientation attain it. All use the prime set {23,29,31,41,43,47}. The full period, with parity and the seven forced prime screens, is **16,618,642,772,661,930**. There are six charts of minimum cardinality with largest guard at most 47; the other three replace 29 by 37, so are not period-optimal.

## Exhaustive but small certificate

Reuse the eight exposed half-offsets 1,10,22,42,58,85,88,93. A useful extra prime can choose exactly one residue containing at least one of those holes and no selected half-offset. Primes not useful for those holes could be discarded, reducing the product. There must be at least six primes. Seven or more give a product at least 23·29·31·37·41·43·47, greater than the stated candidate. If a six-prime set contains a prime at least 59, the cheapest five possible other primes give product at least 23·29·31·37·41·59, again greater. Thus only six-prime sets from 23 through 53 need inspection.

The following replay enumerates the residue lanes (rather than just prime sets) and solves CRT in exact BigInt arithmetic. A successful six-prime chart cannot contain a redundant guard, by the minimum-cardinality theorem; skipping a guard with no new holes during the enumeration therefore loses no six-prime chart. Left-to-right orientation is the one in the source theorem.

```js
const H=[0];
for(const t of [3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2])
 H.push(H.at(-1)+t);
const base=[3,5,7,11,13,17,19].map(p=>{
 const R=Array.from({length:p},(_,r)=>r).filter(r=>!H.some(h=>h%p===r));
 if(R.length!==1)throw Error("not forced");
 return [p,R[0]];
});
const holes=Array.from({length:109},(_,x)=>x).filter(x=>!H.includes(x)&&base.every(([p,r])=>x%p!==r));
if(holes.join()!=="1,10,22,42,58,85,88,93")throw Error("holes");
const primes=[23,29,31,37,41,43,47,53];
const lanes=primes.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!H.some(x=>x%p===r))
 .map(r=>[r,holes.reduce((m,x,i)=>m|(x%p===r?1<<i:0),0)]).filter(([,m])=>m));
const all=[];
function scan(i,m,A,prod){
 if(m===255){if(A.length===6)all.push([prod,A]);return;}
 if(A.length===6||i===primes.length)return;
 scan(i+1,m,A,prod);
 for(const [r,z] of lanes[i])if(z&~m)scan(i+1,m|z,[...A,[primes[i],r]],prod*BigInt(primes[i]));
}
scan(0,0,[],1n);
function crt(A,flip){
 let n=1n,M=2n;
 for(let [p,r] of [...base,...A]){
  if(flip)r=((108-r)%p+p)%p;
  p=BigInt(p);r=BigInt(r);
  while((n+2n*r)%p)n+=M;
  M*=p;
 }
 return [n,M];
}
const min=(A)=>A.reduce((x,y)=>x<y?x:y);
const need=(b)=>{if(!b)throw Error("guard claim");};
const k=min(all.map(([prod])=>prod)), opt=all.filter(([prod])=>prod===k);
need(all.length===31&&all.filter(([,A])=>A.at(-1)[0]===47).length===6);
need(k===1713316897n&&opt.length===3&&opt.every(([,A])=>crt(A,0)[1]===16618642772661930n));
need(min(opt.flatMap(([,A])=>[crt(A,0)[0],crt(A,1)[0]]))===4840782588536467n);
need(min(all.flatMap(([,A])=>[crt(A,0)[0],crt(A,1)[0]]))===5060474564357n);
need((5060474564357n+62n)%29n===0n&&H.includes(31));
```

## Period is not the first starting residue

Among the period-optimal charts in both orientations, the smallest positive CRT representative is 4,840,782,588,536,467. Among all six-guard charts through 53 it is only **5,060,474,564,357**, attained by lanes (23,1),(31,27),(37,10),(43,42),(47,22),(53,35); its period is 27,408,880,132,203,570. This smaller representative is not a prime block: +62 is one of the required selected offsets, and 5,060,474,564,419=29·174,499,122,911. Neither minimum is a lower bound for actual prime blocks, which need not make their intervening composites via any fixed small chart. Conversely a chart certifies the composite holes, not the selected primes.

The [CRT guard atlas](https://github.com/eliottcassidy2000/math/commit/a61842f59d7d96a64c4bdccc0bd661e0933ba4e9) motivates the prime-lane model, the [tournament registration comparison](https://github.com/eliottcassidy2000/math/commit/796ec5f17842b25782b2c7973f306f558d407c10) is a separate example where report cost depends on which finite labels are retained, and the [far-prime joint occupancy law](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) motivates keeping named residues rather than just the prime set.
