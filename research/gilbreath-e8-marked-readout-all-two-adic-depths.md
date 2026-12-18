# The 28-read E8 packet lifts through every two-adic depth

[Riemann's binary E8 packet](https://github.com/eliottcassidy2000/math/blob/1ebd5c2532a7f281c089582f5ed6ef344299020b/research/riemann-kummer-two-extra-parity-e8-ceiling.md) has marked distance 13 on six nuisance bits. The same 28 rows can read the *whole marked exponent* modulo 2^s, at marked distance exactly 13 for every s≥1. No nuisance reconstruction is required. Six changes to entries of the canonical 0/1 matrix suffice, and six are necessary for this particular binary matrix and lift convention.

## Matrix and finite check

Use the first six coordinate bits b as the nuisance row and append their parity to index the even subsets of seven. In ascending order b=0,…,63, keep exactly the masks whose extended subset has weight 2 or 6. The first matrix column is the marked one: 1 at weight 2, 0 at weight 6. This is a linear change of nuisance coordinates from the binary E8 construction, not a different binary packet.

In zero-based indexing, add 2 at these (row,column) entries:

    (0,2), (5,4), (1,3), (9,1), (2,5), (3,6).

Keep these integer entries unchanged when passing to any larger power of two. Modulo 4 the minimum Hamming weight of the report of a **primitive** input (at least one odd coordinate) is 13. In all there are 16,256 primitive inputs, with 36 of weight 13 and 18 of weight 14. The same check on the original 0/1 entries gives 42 primitive inputs of weight 12. This is a failure of the stronger primitive certificate; the weight-12 pure nuisance rivals alone are not marked rivals.

```js
const rows=[];
for(let b=0;b<64;b++){
  const u=Array.from({length:6},(_,i)=>(b>>i)&1);
  const k=u.reduce((a,c)=>a+c,0), w=k+(k%2);
  if(w===2||w===6)rows.push([w===2?1:0,...u]);
}
const patches=[[0,2],[5,4],[1,3],[9,1],[2,5],[3,6]];
function audit(M){
  const count=Array(29).fill(0), marked=Array(29).fill(0);
  for(let n=0;n<4**7;n++){
    const x=Array.from({length:7},(_,i)=>(n>>(2*i))&3);
    if(!x.some(v=>v%2))continue;
    let h=0;
    for(const row of M)if(row.reduce((u,a,i)=>u+a*x[i],0)%4)h++;
    count[h]++;if(x[0])marked[h]++;
  }
  return {count,marked};
}
const A=audit(rows);
if(A.count[12]!==42)throw Error('raw matrix');
const lifted=rows.map(r=>r.slice());
for(const [r,i] of patches)lifted[r][i]+=2;
const L=audit(lifted).count;
if(L.reduce((a,b)=>a+b,0)!==16256 || L.slice(0,13).some(Boolean)
   || L[13]!==36 || L[14]!==18)throw Error('lift check');
```

The six-change lower bound is for this stronger primitive mod-4 condition: each of the six pure nuisance unit vectors has weight 12 under the raw 0/1 matrix, and changing entries outside its column cannot affect it. Thus at least one entry in each nuisance column must change. This proves optimality of the entry-edit count for the primitive certificate, not minimum physical bank size or minimum edits if one allows failures on pure nuisance inputs.

## Why order four suffices at arbitrary depth

Consider a difference x between two inputs with *different marked exponents* modulo 2^s. Divide the coordinates by their largest common power of 2, leaving a primitive difference y modulo 2^a with a≥1 and with nonzero marked coordinate. Factoring out a common power of 2 does not affect which physical coordinates vanish at the original precision.

* If a=1, the marked coordinate is odd and the exact binary E8 distance gives weight at least 13.
* If a≥2, the order-four projection of y is primitive, so the finite check supplies at least 13 nonzero rows modulo 4. Those rows remain nonzero at depth a.

The distance is sharp: take a binary marked difference of weight 13 at the top bit, namely scale it by 2^(s−1). Consequently the marked value can be recovered with t wrong readings and f flagged erasures whenever 2t+f≤12. Conversely a pair at distance 13 rules out a uniform guarantee once 2t+f≥13. This uses only the minimum distance between different marked values.

For Kummer realization, pick seven distinct odd support primes, including the marked prime 3. No nontrivial positive squarefree product of them has fundamental discriminant dividing a power of 2. By the [even-order Kummer classification](https://github.com/eliottcassidy2000/math/blob/258bf9fa55aa18d8ca340fddf8344055753d04ad/research/gilbreath-signed-shell-kummer-sensor-spectrum.md), all prescribed rows modulo 2^s occur at infinitely many eligible auxiliary primes, up to multiplication by a unit. Choose distinct primes for the 28 rows. Unit multiplication does not change the set of distinguishing rows. This provides existence at each depth, not a prime size bound or a simultaneous fixed bank for unbounded s.

## Archive crosswalk

The [March Hecke/Moonshine bridge](https://github.com/eliottcassidy2000/math/commit/3a90e60e69af0d9a13bfdd27f46781c68ecee94a) juxtaposed E8 and tournament vocabulary; here the exact transfer is the fixed binary row packet, not an equivalence of the surrounding objects. The [July detuned-runner lift](https://github.com/eliottcassidy2000/math/commit/6f0edd14ba574d038889e37e3110d9bc975524af) retained a low-precision base case under a change of scale; dividing by the common input valuation serves that role here. The [December eight-plane Walsh saturation ledger](https://github.com/eliottcassidy2000/math/commit/a4891b320a333e69c4187399a01f1df17c40bc5b) keeps the layers that a plain binary truncation loses. Here it is exactly the second digit of six coefficients that suffices. This is an auxiliary readout, not a theorem on prime gaps.
