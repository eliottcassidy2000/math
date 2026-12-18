# Two residue clocks for square marks at the least-gap Collatz split

Keep the named minimum m=25339+24576t and the other mandatory odd site z=45217+49152t in the [0110 fifth target-adjacency chart](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md). The archived [144 ledger](https://github.com/eliottcassidy2000/numerology/blob/main/144/README.md) includes the distinction between a tournament read and a smaller phase label, and the [Moore–Pisano chart](https://github.com/eliottcassidy2000/math/blob/79dc55ca6143af100afa2506f95651fa6d2dc34b/05-knowledge/results/moore_1596_hexagon_duality_20261205/README.md) gives an actual 144-period comparison. The [144-wrap Petersen chart](https://github.com/eliottcassidy2000/math/blob/b9cd08d7f8eb0035949191e5927f56954004bbe1/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) is a different 144: it measures allowable wraps, not an orbit period. Here we explicitly use 144 and 1440 as congruence moduli, not as claims that those three mechanisms coincide. The [144-to-1440 arity example](https://github.com/eliottcassidy2000/math/blob/main/research/artin_sharp_integral_local_alias_size_by_named_return_arity_20261214.md) likewise warns that retaining one more local direction can expose a hidden distinction.

## The marked exit equation

A positive +1 square-sum exit with even halving count a from a site x has even square root r and satisfies

    (2^a+3)x+1 = 2^a r².

On a cycle its marked source is 2 mod 3 and r is a multiple of 3. The complementary form for the landing y is (2^a+3)y−1=3r². **Do not interchange source and landing.** At the two named sites the useful unconditional source test is the ordinary successor equation plus the actual marked halving valuation. In fact these sites already have exact outgoing valuations: m≡3 mod 4 makes a=1; z≡1 mod 8 makes a=2. Thus m cannot itself start a square-sum edge. At z, substituting a=2 gives 7z+1=4r², and since z≡1 mod16 the left side is 8 mod16, impossible for even r. Neither can be a source mark anywhere in this chart.

The finer two-clock test instead asks whether each named site could be the **landing** of a square-sum edge from within the same positive cycle. The root is 0 mod 6 because the source is an odd ternary unit. Substituting y=m and y=z into the complementary equation gives the following results.

- z is never a landing, even modulo 144. In fact z≡1 mod 16 suffices: for a=2 the left side is 6 mod 16, and for all later even a it is 2 mod 16, neither equal to 3 times an even square.
- At m, modulo 144 the parameter clock has exactly three classes. Modulo 1440 it has 15 classes; the additional coordinate is the mod-5 lift (with one extra dyadic digit). Classes t≡1,6,11 mod15 all fail, whatever the even marked exponent. In particular this is a necessary square-mark filter, **not** an exclusion of the t candidates as cycles when no incoming mark is required.
- Beyond a≥6 the halving-exponent phase is periodic mod 12 for 1440: 2^a is zero mod32 and its order mod45 is 12. Since a=2 fails modulo 32 and a=4 has a separate dyadic value, testing 2,4,6,8,10,12,14,16 suffices. The exact allowed initial rows for t=0,…,14 are listed in the replay below.

The residue filter retains the two names that the affine descent sieve already shows cannot safely be merged. It is complementary to the global [square-exit move budget](https://github.com/eliottcassidy2000/math/blob/ab2be9267125d310f344f0e83d140435127c55a8/research/collatz-square-mark-tight-dag-311-over-twenty.md): this asks which fixed chart sites could carry marks at all.

```js
const A=[2,4,6,8,10,12,14,16];
function table(M,B,S,period){
 return Array.from({length:period},(_,t)=>A.filter(a=>{
   const y=B+S*t;
   for(let r=0;r<M;r+=6)if(((2**a+3)*y-1-3*r*r)%M===0)return true;
   return false;
 }));
}
const u=table(144,25339,24576,3);
const v=table(1440,25339,24576,15);
if(JSON.stringify(u)!=="[[2,8,14],[4,10,16],[6,12]]"||
 JSON.stringify(v)!=="[[8,14],[],[12],[8,14],[10],[6,12],[],[4,16],[6,12],[14],[4,10,16],[],[8],[4,10,16],[6]]"||
 table(144,45217,49152,3).some(x=>x.length)||
 table(1440,45217,49152,15).some(x=>x.length))throw Error("gate");
```
