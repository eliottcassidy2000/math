# Exact gap-flip returns in the Fermat tournament cube

2026-12-11 · Lagrange. The [Fermat clock dictionary](hardy_a000568_tournament_dictionary_fermat_frobenius_paley_20261211.md) sends a gap flip to p ordinary arc reversals in a cyclic tournament of prime order p. **Exactly φ(p−1)/2 ordinary cyclic classes at every prime p≥5 have a one-gap flip that returns to their own class.** Each has precisely two such flips at each marked representative. At p=3 there is one class and one flip. At the first five Fermat primes the class counts are 1,1,4,64,16384. This is a loop in the gap-flip quotient, not a loop of a single ordinary arc in the full metagraph.

There is also an exact distance enumerator for *all* marked multiplier returns at a Fermat prime. Let 2g=p−1 and let ν range over ordinary cyclic tournament classes at that order. In each ν use any cyclic representation D and let d denote distance in the g-dimensional gap cube. Then
```
 Σ_ν Σ_{a∈F_p×} z^{d(D,aD)}
 = [2^g + Σ_{m|g} φ(2g/m) ((1+z)^(g/m)−(1−z)^(g/m))^m]/(2g).
```
This counts each choice of returning multiplier even if different multipliers have the same radius; it does not count least shortest paths to distinct ordinary classes.

## The loop is a single block in multiplicative exponent order

Encode D by its indicator on the cyclic group of exponents Z/(2g) for any primitive root. The antipodal constraint is that the two bits a distance g apart are complementary. Multiplication becomes translation. A returning gap flip means the translated indicator differs in exactly two exponent positions, as each gap is an inverse pair. We can read those positions as the two bit transitions around the cycles of that translation.

If the translating multiplier has odd order, its translation cycles are disjoint from their antipodes and occur in pairs. Each cycle has an even number of bit transitions, so the total is a multiple of four. If the order is even, every translation cycle contains its antipodal half-turn. Each therefore has at least two bit transitions. Having exactly two forces exactly one translation cycle, so the multiplier must be primitive. Along that primitive multiplier's cyclic order, exactly two transitions mean one solid block of ones. Its length is g by the antipodal rule.

Conversely a length-g block has the required return from shifting one step in either direction. A shift by t positions in this order has gap distance min(t,2g−t) for 0≤t≤2g, because two half-circles differ on twice that many exponent sites. Therefore only the primitive step and its inverse are possible one-gap witnesses when p≥5. All interval translates for that pair of steps form one class, and different step/inverse pairs cannot give the same class. The identification of ordinary cyclic isomorphism with multiplier equivalence at prime order is the Sylow-normalizer argument in the Fermat clock note, which does not require p−1 to be a power of two.

This also gives disjoint explicit belts of length 2g in the marked gap cube: consecutive translates flip one coordinate, the opposite translate is the converse, and each half-belt is a geodesic changing every coordinate exactly once. A one-arc flip of an ordinary cyclic tournament cannot return to its own class, since cyclic tournaments are regular and the flip changes the two endpoint degrees. The distinction between these two move scales is essential.

## All return radii at a Fermat prime

Now assume 2g is a power of two; the multiplier action is free because any stabilizing nontrivial subgroup would contain the antipodal multiplier, which reverses all signs. A nontrivial translating step with gcd m against 2g has m exponent cycles, each of length 2g/m, and each descends to a gap cycle of length g/m. Its antipodal half-turn forces the mismatch parity on the gap cycle to be odd. For each odd mismatch subset there are two choices of the initial sign, after which all signs on that cycle are determined. Its count polynomial is therefore `(1+z)^(g/m)−(1−z)^(g/m)`. The m cycles are independent, and there are φ(2g/m) translations of that type. The identity contributes 2^g assignments. Summing and dividing by the free orbit size 2g gives the formula.

This shows a sharp distinction between the marked Frobenius clock and the full multiplier group. For p=F_k let r=2^k so the Frobenius has order 2r. Its smallest gap distance over all tournaments under one tick is g/r: all g/r gap cycles need an odd mismatch, and exactly one on each is attainable. At p=17 it needs at least two changes even though four ordinary classes have a one-gap return via a primitive multiplier. At p=257 it needs at least 16. The return classification at prime p does not extend by this argument to all ordinary cyclic isomorphisms at composite F_k.

## Exact replay at small primes

~~~js
for(const p of [3,5,7,11,13,17,19]){
 const g=(p-1)/2,N=2*g,full=(1<<g)-1;
 const units=Array.from({length:N},(_,i)=>i+1);
 const mul=(b,z)=>{
   let out=0;
   for(let i=1;i<=g;i++){
    const r=(z>>(i-1)&1)?i:p-i,x=b*r%p;
    if(x<=g)out|=1<<(x-1);
   }
   return out;
 };
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 const phi=units.filter(x=>gcd(x,N)===1).length;
 let loops=0;
 for(let z=0;z<=full;z++){
   let rep=z,ct=0;
   for(const a of units){
    const y=mul(a,z),delta=y^z;
    if(y<rep)rep=y;
    if(delta && !(delta&(delta-1)))ct++;
   }
   if(rep===z&&ct){if(ct!==(p===3?1:2))throw Error([p,z,ct]);loops++;}
 }
 if(loops!==(p===3?1:phi/2))throw Error([p,loops]);
}
~~~
