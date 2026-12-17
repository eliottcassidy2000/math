# Exact two-gap admissible prime-run ceilings through gap 42

This is a separate lane from the [residue-zero gap-budget frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md). It comes from the [first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/01e46c5b7d8efa5e85f105d4345c6f1f7da99725/atlases/first-42-erdos-structural-index.md) and its two-level difference test.

Let the allowed full gaps be 2a and 2b, with a,b opposite nonzero residues mod 3. Above prime 3, each prime must change to the other nonzero residue, so these gaps alternate. Fix the orientation starting with a. Write S=a+b. For an odd prime q∤S, scale the offsets by (2S)^−1 modulo q. The two tracks of an L-site prefix are the residue intervals [0,ceil(L/2)−1] and [c,c+floor(L/2)−1], where c is the least nonnegative residue of a/S. A translate can avoid zero exactly when the union does not fill q.

If c>0, at length 2k the first interval must reach c−1 and the second must reach q−1; equivalently k≥max(c,q−c). At length 2k+1 the first requirement drops to k≥c−1, so k≥max(c−1,q−c). These conditions are also necessary for coverage: otherwise the gap after the first interval or after the second survives, even accounting for wrap. The first forbidden length is the smaller even/odd threshold. If c=0 the larger interval must have length q, so the ceiling is 2q−2. If q divides S, there are at most two residues and no obstruction at that odd prime. The prime 2 does not obstruct the odd starting value.

The minimum ceiling over primes is the exact **admissible** length: for every prime up to the number of sites pick a missing translate independently and apply CRT. Larger primes cannot be fully covered by so few sites. Admissibility does not ensure the marked sites are prime or that all intervening unmarked sites are composite.

For the 98 ordered orientations with both gaps at most 42, the histogram of ceiling to count is `{"4":14,"5":16,"6":24,"7":18,"8":16,"9":2,"10":2,"11":3,"12":3}`. Only **(14,16), (28,2), (28,32)** admit 12 sites. In seven orientations a later prime improves on the first q∤S. The full list is `[[10,26],[10,38],[20,34],[26,40],[34,20],[38,10],[40,26]]`.

The six-site ceiling for (8,22) is attained by actual consecutive primes: 61223, 61231, 61253, 61261, 61283, 61291. Every number in this interval was checked. These half-gaps alternate 4,11, so their first differences are seven and the next row is zero. This is a finite instance of the reset mechanism, not a general Gilbreath proof.

```js
const run=()=>{
const ps=[3,5,7,11,13,17,19,23,29,31,37,41], hist={},top=[],late=[];
function cap(a,b,q){
 const S=a+b;if(S%q===0)return Infinity;
 let c=0;while((c*S-a)%q!==0)c++;
 if(c===0)return 2*q-2;
 return Math.min(2*Math.max(c,q-c),2*Math.max(c-1,q-c)+1)-1;
}
const report=[];
for(let a=1;a<=21;a++)for(let b=1;b<=21;b++){
 if(a%3===0||b%3===0||(a+b)%3!==0)continue;
 const v=ps.map(q=>cap(a,b,q)),M=Math.min(...v);
 hist[M]=(hist[M]??0)+1;if(M===12)top.push([2*a,2*b]);if(v.find(Number.isFinite)>M)late.push([2*a,2*b]);
 const good=(L,q)=>{const S=new Set([0]);let x=0;for(let i=0;i<L-1;i++){x+=2*(i%2?b:a);S.add(x%q);}return S.size<q;};
 if(!ps.every(q=>good(M,q))||ps.every(q=>good(M+1,q)))throw Error("direct wheel test");
 report.push([2*a,2*b,M]);
}
const isprime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const example=Array.from({length:69},(_,i)=>61223+i).filter(isprime);
if(example.join()!=="61223,61231,61253,61261,61283,61291")throw Error("consecutive witness");
return {hist,top,late,example,report};

};
const r=run();
if(r.report.length!==98 ||
 JSON.stringify(r.hist)!=="{\"4\":14,\"5\":16,\"6\":24,\"7\":18,\"8\":16,\"9\":2,\"10\":2,\"11\":3,\"12\":3}" ||
 JSON.stringify(r.top)!=="[[14,16],[28,2],[28,32]]" ||
 r.late.length!==7)throw Error("census");
```
