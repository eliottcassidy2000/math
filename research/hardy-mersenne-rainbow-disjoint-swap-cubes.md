# Disjoint rainbow swaps give exact weighted cubes of marked packings

Fix odd (m), (N=2^m-1), and a starting vertex of a rainbow walk with steps (2^i) for (0le i<m). Pick (r) pairwise disjoint consecutive two-step blocks in the written walk. Allow the two steps in each block to swap independently. Let (d_j) be the even member of the two complementary cyclic gaps between the exponents in block (j), and let (P(S)) be the unique progression packing for the marked leave with swaps (S).

Then, for all (S,T),
[
 |P(S)setminus P(T)|=sum_{jin S\triangle T}(2^{d_j}-1).
]
More strongly, the sets of named progressions changed by the individual swaps have disjoint supports, and each is independent of the state of the other blocks. In particular one fixed named progression incidence per block decodes the entire swap vector. No fewer than (r) binary reads can decode all (2^r) vectors, even adaptively.

## Why the local costs add

Use the [single-swap interval proof](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md). In any layer (ell), each pair occupies a fixed physical half-open interval of step (2^ell), following multiplication by (2^{-ell}) in the cyclic coordinate. Its length is the sum of the two normalized step lengths, independent of their order. Thus the blocks are disjoint as sets of physical midpoints **within each layer**. This disjointness uses half-open intervals, not closed segments with common endpoints.

If the two swapped steps do not include layer (ell), the cut and all positions outside their block are unchanged. If the block includes layer (ell), its swap moves the cut by the other normalized step length, an even integer. Outside that block this change has no wrap across the cut and preserves parity, so those physical midpoints are again unchanged. The single-swap proof thus localizes the change to the fixed block in every layer. Swapping a different block cannot change anything there, so the changes commute with disjoint supports on the progression addresses ((ell,x)). The single-block costs add. This also embeds a weighted Hamming cube into the binary incidence matrix, not merely a cube in a graph of swap moves.

At 31 sites the written exponent order (0,1,2,3,4), paired at (01) and (23), gives a square whose sides cost 15 and opposite corners cost 30. The order (0,2,1,3,4), paired in the same positions, gives sides 3 and opposite corners 6. Both examples change eight leave edges across opposite corners. For any odd (m), pair successive positions in the cyclic exponent order with stride 1 to obtain a full (lfloor m/2floor)-cube with every weight (2^{m-1}-1), or stride 2 for every weight 3. These attain the extreme diameters for this two-step disjoint-block model.

The argument is for marked packings: it neither descends to the affine quotient nor claims independent repair costs for swaps sharing a step. The latter can no longer be localized to fixed disjoint physical intervals. It also does not say that arbitrary faulty leaves have integer fills. The exact inverse with valid leaves and the odd-degree endpoint obstruction for slipped holes answer different questions.

## Exhaustive replay

The code checks all written permutations at (m=3,5,7), with every nonempty subset of the standard consecutive pairs (6, 360, and 35,280 checks). Comparing against the unflipped state for every written permutation checks arbitrary pairs of cube vertices as well.

```js
function pack(w){
 const m=w.length,N=(1<<m)-1,X=new Uint8Array(m*N),starts=[0];
 for(let i=0;i<m;i++)starts.push(starts[i]+(1<<w[i]));
 for(let j=0;j<m;j++){
  const l=w[j];let s=1;
  for(let z=1;z<m;z++){
   const u=(w[(j+z)%m]-l+m)%m,A=1<<u;
   if(!(u&1))for(let t=s+(s&1);t<s+A;t+=2)X[l*N+(starts[j]+t*(1<<l))%N]=1;
   s+=A;
  }
 }
 return X;
}
function* perm(w,i=0){if(i===w.length){yield w.slice();return;}for(let j=i;j<w.length;j++){[w[i],w[j]]=[w[j],w[i]];yield* perm(w,i+1);[w[i],w[j]]=[w[j],w[i]];}}
let counts={};
for(const m of [3,5,7]){
 let checks=0,r=m>>1;
 for(const w of perm(Array.from({length:m},(_,i)=>i))){
  const P=pack(w),delta=[];
  for(let j=0;j<r;j++){let a=(w[2*j+1]-w[2*j]+m)%m;if(a&1)a=m-a;delta.push(2*((1<<a)-1));}
  for(let S=1;S<(1<<r);S++){
   let z=w.slice(),want=0;
   for(let j=0;j<r;j++)if(S>>j&1){[z[2*j],z[2*j+1]]=[z[2*j+1],z[2*j]];want+=delta[j];}
   const Q=pack(z);let got=0;
   for(let x=0;x<P.length;x++)got+=P[x]^Q[x];
   if(got!==want)throw Error(JSON.stringify([w,S,got,want]));
   checks++;
  }
 }
 counts[m]=checks;
}
console.log(counts);
```
