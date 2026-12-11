# Erdős #50 at 3/4: the one-or-two-prime unit-return grammar is finite

**Proved with exact finite certificates.** Starting at the empty selection, repeatedly append either one or two increasing primes, requiring numerator defect 1 at the end of each packet. This gives exactly six nonempty selections:
    
    (5), (5,17), (5,17,257), (5,17,257,65537),
    (5,17,353,929), (5,17,353,929,83623937).

In particular both leaves stop even when allowed a two-prime repair. This rules out this whole grammar as a source of weighted atoms approaching 3/4. It does **not** rule out returns with packets of length three or more, unit selections in other grammars, or the full local law. This extends [Euler's unit-defect repair formula and detour](https://app.slack.com/archives/C0CR5PHT4LR/p1796963735254789).

## Return divisor, 2-adic jump, and finite tree

Write M=4∏(p−1), B=∏p, D=M−3B. The current value is 3/4+D/(4B), and appending p takes D to Dp−M and M to M(p−1). After one prime a unit state can return to 1 only at p=M+1, producing M². With two primes the equation is (p−M)(q−M)=M²−M+1. Both exceed M: any intermediate nonpositive defect makes the final defect negative, as the ratio strictly decreases. For p≤q, let d=p−M≤sqrt(M²−M+1) and e=(M²−M+1)/d. This enumerates even non-increasing/repeated candidates before the prime checks; all successful candidates have p<q and are larger than the previous primes. The outgoing M is M(p−1)(q−1). At any unit state, B=(M−1)/3, so the gap of a selected node is precisely 3/(4(M−1)). The largest reachable M below is 6992962672132096, giving a positive fixed minimum gap.

There is also an exact valuation rule for any two-prime return. Let s=v₂(M). If t=v₂(d−1)<s, then v₂(e−1)=t from de≡1 mod 2^s, so the new 2-adic level is s+2t. Otherwise write M=2^s u, d=1+2^s a, e=1+2^s b. Here a+b≡−u mod 2^s, so one new p−1,q−1 has valuation s and the other strictly larger. In particular on a pure Fermat step M=2^(2^k), every prime factor l of Φ₆(M) has ord_l(2)=3·2^(k+1): l is not 3, 2^(2^k) has order six, and the indicated order is the unique possibility. Thus every d≠1 has d≡1 mod 3·2^(k+1), and for an off-rail return d<M implies k+1≤t<2^k. At M=256 this predicts the observed 8+2·5=18 exactly from d=97.

## Exact replay

Use these data and this short verifier (decimal strings ensure no precision issue). An accepted pair is marked by a zero witness; all others supply one member and either a nontrivial gcd or a Fermat compositeness witness. The primality table is a fully factored p−1 certificate: the modular order is exactly p−1, which forces p prime. The same candidate table certifies excluded one-step returns because d=1 always includes p=M+1; check that number explicitly for the two leaves.

~~~js
const DATA={"cert":[["3","2",["2"]],["13","2",["2","2","3"]],["5","2",["2","2"]],["17","3",["2","2","2","2"]],["241","7",["2","2","2","2","3","5"]],["257","3",["2","2","2","2","2","2","2","2"]],["97","5",["2","2","2","2","2","3"]],["7","3",["2","3"]],["673","5",["2","2","2","2","2","3","7"]],["65537","3",["2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2"]],["11","2",["2","5"]],["353","3",["2","2","2","2","2","11"]],["29","2",["2","2","7"]],["929","3",["2","2","2","2","2","29"]],["193","5",["2","2","2","2","2","2","3"]],["23","5",["2","11"]],["47","5",["2","23"]],["137","3",["2","2","2","17"]],["115903","3",["2","3","3","47","137"]],["22253377","5",["2","2","2","2","2","2","3","115903"]],["18446744069414584321","7",["2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","3","5","17","257","65537"]],["67","2",["2","3","11"]],["180097","10",["2","2","2","2","2","2","2","3","7","67"]],["43","3",["2","3","7"]],["577","5",["2","2","2","2","2","2","3","3"]],["19","2",["2","3","3"]],["229","6",["2","2","3","19"]],["579535339","34",["2","3","43","17","577","229"]],["83623937","3",["2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","2","11","29"]],["37","2",["2","2","3","3"]],["109","6",["2","2","3","3","3"]],["331","3",["2","3","11","5"]],["1721","3",["2","2","2","5","43"]],["751","3",["2","3","5","5","5"]],["2584943","5",["2","1721","751"]],["30802180789","2",["2","2","3","3","331","2584943"]],["1103","5",["2","19","29"]],["132361","7",["2","2","2","3","5","1103"]],["173","2",["2","2","43"]],["1643501","2",["2","2","5","5","5","19","173"]],["3287003","2",["2","1643501"]],["953230871","13",["2","5","29","3287003"]],["30280941915943441","11",["2","2","2","2","3","5","132361","953230871"]]],"out":[["4",["13"],[["1","0","0"]]],["16",["241"],[["1","0","0"]]],["256",["97","673"],[["1","0","0"],["97","0","0"]]],["65536",["193","22253377"],[["1","4294967297","3"],["193","22318913","2"]]],["4294967296",["18446744069414584321"],[["1","4294967297","3"]]],["83623936",["67","180097","579535339"],[["1","6992962672132097","2"],["67","83624003","2"],["180097","83804033","2"],["12066499","95690435","2"]]],["6992962672132096",["13","37","109","30802180789","30280941915943441"],[["1","6992962672132097","2"],["13","3761655917987149868754656841413","2"],["37","6992962672132133","2"],["481","6992962672132577","2"],["109","6992962672132205","2"],["1417","6992962672133513","2"],["4033","6992962672136129","2"],["52429","6992962672184525","2"],["30802180789","6992993474312885","2"],["400428350257","6993363100482353","2"],["1139680689193","6994102352821289","2"],["14815848959509","7007778521091605","2"],["3357437706001","6996320109838097","2"],["43646690178013","7036609362310109","2"],["124225195122037","7117187867254133","2"],["1614927536586481","8607890208718577","2"]]]]};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
function pow(a,b,n){let z=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)z=z*a%n;return z;}
const ok=(a)=>{if(!a)throw Error("certificate rejected");};
const primes=new Set([2n]); const comp=new Set();
for(const row of DATA.cert){
  const [p,a]=row.slice(0,2).map(BigInt), f=row[2].map(BigInt);
  ok(f.every(x=>primes.has(x))&&f.reduce((x,y)=>x*y,1n)===p-1n);
  ok(pow(a,p-1n,p)===1n&&f.every(x=>gcd(pow(a,(p-1n)/x,p)+p-1n,p)===1n));
  primes.add(p);
}
const seen=new Set(DATA.out.map(r=>BigInt(r[0]))), moves=[];
for(const [ms,fs,rs] of DATA.out){
  const m=BigInt(ms), f=fs.map(BigInt), n=m*m-m+1n;
  ok(f.every(x=>primes.has(x))&&f.reduce((x,y)=>x*y,1n)===n);
  const divisors=new Set([1n]);for(const a of f)for(const d of [...divisors])divisors.add(a*d);
  const small=new Set([...divisors].filter(d=>d*d<=n));
  for(const rr of rs){
    const [d,b,w]=rr.map(BigInt);ok(small.delete(d));
    const p=m+d,q=m+n/d;
    if(!b){ok(w===0n&&primes.has(p)&&primes.has(q)&&p<q);
      ok(seen.has(m*(p-1n)*(q-1n)));moves.push([m,p,q]);}
    else{ok((b===p||b===q)&&w>1n&&w<b&&
      ((gcd(w,b)>1n&&gcd(w,b)<b)||pow(w,b-1n,b)!==1n));comp.add(b);}
  }
  ok(small.size===0);
}
for(const m of seen)if(primes.has(m+1n)){ok(seen.has(m*m));moves.push([m,m+1n]);}
else ok(comp.has(m+1n));
const by=new Map([[4n,new Set([""])]]);
for(const m of [...seen].sort((a,b)=>a<b?-1:1))for(const prefix of by.get(m)??[])
for(const [u,...r] of moves)if(u===m){
  const t=r.reduce((v,p)=>v*(p-1n),m), key=[prefix,...r].filter(x=>x!=="").join(",");
  ok(!prefix||r[0]>BigInt(prefix.split(",").at(-1)));
  if(!by.has(t))by.set(t,new Set());by.get(t).add(key);
}
ok([...by.values()].reduce((a,s)=>a+s.size,0)===7);
console.log([...by.entries()].map(([m,x])=>[String(m),[...x]]));
~~~

An all-start variant: the reciprocal power series of reachable M, counting distinct packet paths, converges at every real exponent s>0 for any fixed unit start, regardless of whether that start's tree is finite. There is at most one child M² and at most τ(M²−M+1) pair children, each at least M³. Using τ(n)=O_ε(n^ε), the total child s-weight is eventually at most half the parent s-weight. Only finitely many states occur below the resulting fixed threshold, including multiplicity, since M grows and each branching is finite. So any such tree has O_s(X^s) nodes up through X; this bound alone would not make its weighted mass o(h).

## Archive connections

* [Egyptian-fraction q-bridge](../../07-reflections/lrc-egyptian-q-bridge-s397.md): the two-denominator divisor trick has the same elimination shape, but the residual multiplicative term shifts the square to Φ₆.
* [Sylvester lossless encoding](../../07-reflections/sylvester-mersenne-lossless.md): the same Φ₆ appears as an iteration there; the repair grammar instead factors it, assembling its two complementary parts.
* [Rule 30 cyclotomic Hasse packet](../../04-computation/rule30_cyclotomic_hasse_packet_thm4064.py): retain exact conductor and depth jointly. The order 3·2^(k+1) gives the forced divisibility of d−1, and its actual excess beyond that part determines the new valuation.
