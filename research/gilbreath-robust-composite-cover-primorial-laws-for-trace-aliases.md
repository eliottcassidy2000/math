# Robust composite covers separate the trace aliases at every multiplicity

With the start fixed to 1 mod 6, let each previously uncovered even hole in a short collar need **k distinct covering primes ≥5**. This lets a certificate survive any k−1 erasures of used free-prime factors. The mod-6 mark is immune; odd holes and already forced multiples of three are not part of this redundancy test. This is an exact factor-certificate condition, not a model of the prime endpoints.

For the actual-equal-wall aliases A=1212221 and B=1222121 (post-4 gaps in units of six), the nearest-product and least-maximum-prime problems agree on one primorial for every k≥2:
```
A:  p_(15k−9)#      B:  p_(15k−8)#,
```
where p_j is the j-th prime, counting 2 and 3. They agree at k=1 (31#), but **at every higher multiplicity B needs exactly one more prime**. At k=2 the costs are 73# and 79#, so the ratio is 79, even though their one-cover costs are equal and their ordinary wall traces and gap multisets agree.

The widest observed 6/12 collar C=22111212 has the law **p_(16k−12)#** for all k≥3. At k=3 it ties A at 151#; above that it is strictly more expensive. These are exact over all primes, for the specified marked holes.

## Capacity loss and a finite saturation test

For a free prime p let c_p be the largest number of named holes it can cover while striking no protected endpoint. One chosen phase contributes at most one hit to each of those holes. Hence if a cover uses f free primes and there are H named holes, total coverage is at most
```
f + S,       S=Σ_(p≥5) max(c_p−1,0).
```
Only primes at most half the span can have c_p≥2, since every offset is even. So f≥kH−S, and the product is at least the primorial with index kH−S+2. Its highest prime is also a necessary cutoff. This bound uses capacity but not arbitrary choices of residues from incompatible cover phases.

For A, (H,S)=(15,11); for B, (15,10); for C, (16,14). Explicit CRT phase choices at k=2,2,3 respectively attain the lower bound. The largest used primes 73,79,151 already exceed half the span. If a certificate attains the bound at one such k, append the next H primes, assigning one to each hole. They are all above half the span, so each can hit the chosen hole without touching any endpoint or other hole. The new certificate attains the updated bound. This proves the infinite law by induction; it does not extrapolate a hand-counted search.

The [two actual trace aliases](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md) make the separation concrete. The [matching tail](https://github.com/eliottcassidy2000/math/blob/5f69bf30df4d97e7fab2940c9079fadedc51772c/research/gilbreath-composite-cover-global-optima-matching-reservoir.md) supplies a way to find the small saturation certificates. Our [all-prime joined-collar audit](https://github.com/eliottcassidy2000/math/blob/7aa42dda49f21b2e2c7e6a013bd8e46d55e38dee/research/gilbreath-composite-cover-all-prime-product-optima-and-53-trade.md) already closes the two single-cover joint cases: spacing 192 can trade 11 and 17 for 53. Here the additional move is proving that visible capacity becomes the full price at *every* sufficiently redundant level.

## Base certificate replay

Each array lists the struck residues, in order of free primes 5 up to the indicated cutoff. CRT sets the start to the negative of each named residue. The code checks endpoint protection and each distinct-prime multiplicity, and independently computes the capacity deficit from all possible multihole primes.

```js
const primes=[];for(let p=2;p<=151;p++)if(primes.every(q=>p%q))primes.push(p);
const tests=[
 ["1212221",2,73,15,11,[1,6,2,8,7,16,12,8,29,17,7,42,42,36,30,30,18,18,12]],
 ["1222121",2,79,15,10,[3,5,6,3,6,16,12,8,29,29,19,5,42,36,36,30,30,24,24,18]],
 ["22111212",3,151,16,14,[2,3,8,10,2,3,1,12,10,35,25,23,13,7,54,54,54,48,48,48,42,42,36,30,30,24,22,18,18,18,12,6,6,6]]
];
for(const [w,k,limit,m,S,phase] of tests){
 const E=[0,4];for(const a of w)E.push(E.at(-1)+6*Number(a));
 const H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 const D=E.at(-1)/2,P=primes.filter(p=>p>=5&&p<=limit);
 let gain=0;
 for(const p of primes.filter(p=>p>=5&&p<=D)){
  const occ=new Int32Array(p);for(const h of H)occ[h%p]++;
  for(const e of E)occ[e%p]=0;
  gain+=Math.max(0,Math.max(...occ)-1);
 }
 if(H.length!==m||gain!==S||P.length!==k*m-S||phase.length!==P.length||limit<=D||
    E.some(e=>P.some((p,i)=>e%p===phase[i]))||
    H.some(h=>P.filter((p,i)=>h%p===phase[i]).length<k))
    throw Error("capacity or witness");
}
```
No part of the robust cover forces the endpoints prime or proves Gilbreath.
