# Dyadic Gilbreath block copies: Pascal pulses and a single-pair certificate

The [nonlinear zero-insertion law](https://github.com/eliottcassidy2000/math/blob/96ad7679b37cf0d08e41ef25e0a4f092ab829db7/research/fermat-gilbreath-dyadic-nonlinear-zero-insertion-deck-height.md) replaces each entry by one nonzero marked cell. Allow a fixed nonnegative integer mask w of length L instead: replace a by the block a*w, and concatenate those blocks in their given order. Write this map V_w and D for adjacent absolute differences. The exact question is whether `D^L V_w = V_w D` on all nonnegative tapes.

* **A nonzero mask of any integer heights still forces L to be a power of two.** Replacing the zero insertion by an arbitrary fixed block does not bypass the dyadic restriction.
* At dyadic L, every shifted Pascal mask `X^s(1+X)^r` over F2, read as zeroes and positive equal heights in one block, works for all tapes, for 0≤r<L and 0≤s≤L−1−r.
* For binary masks at L=1,2,4,8,16, this list is exact, with **1, 3, 10, 36, 136** masks. Just the input pair **(3,1)** rejects every other nonzero binary mask at these sizes. The input pair **(2,1)** accepts every mask at these sizes, so it would miss all these exclusions. The classification beyond L=16 is not claimed.

For instance the block 0110 works at L=4: it is the interior translate of the first Pascal row, not a Cartesian subcube of the two binary address digits. By contrast the endpoint mask 1001, when applied to (3,1), gives output (2,2,0,0) after four differences, rather than (2,0,0,2). The entire binary parity test accepts it anyway.

## Proof of the universal statements

For a nonzero integer mask divide all its entries by their greatest common power of two; homogeneity of D makes this harmless. The normalized mask polynomial P is now nonzero over F2. Use a single original nonzero entry with zero surroundings and view a row as a Laurent polynomial in the backwards address variable. Reducing the proposed identity mod 2 gives
```
(1+X)^L P(X) = (1+X^L) P(X).
```
Cancel P in the Laurent polynomial domain. Lucas' theorem, or binary factorization of (1+X)^L, now forces L dyadic. This necessary test cannot see which mask works at a dyadic L, since cancellation then makes the identity automatic modulo 2 for *every* mask.

For sufficiency, work on an infinite tape extended with zeroes. After r<L fine difference steps on the zero-inserted tape, the original source cones are disjoint. Within each source's cone the height pattern is exactly its height times the binary Pascal stencil of order r. Shift the result so that this stencil starts at address s in the block. Thus V_w is a shift of `D^r U_L` (times a constant height factor if desired). The operators D and shift commute, so the dyadic `D^L U_L=U_L D` gives the claim. Restricting to finite tapes is legitimate because every output tested lies inside the original local dependency interval. The family consists of L(L+1)/2 distinct masks: their first and last nonzero addresses identify s and r. It combines named shifts and physical integer heights, rather than only parity or only a count of occupied cells.

## Exact finite exclusion

Each length-L output cell uses two adjacent source blocks, so any failing two-input test is already a universal counterexample. The code checks *all* binary masks at the sizes stated above. Sufficiency of passing masks does not depend on the exhaustiveness of a height search; the universal Pascal proof supplies it.

```js
function test(L,m,a,b){
 const X=new Uint16Array(2*L);
 for(let i=0;i<L;i++)if(m>>i&1){X[i]=a;X[i+L]=b;}
 for(let n=2*L-1;n>=L;n--)for(let j=0;j<n;j++)X[j]=Math.abs(X[j+1]-X[j]);
 for(let j=0;j<L;j++)if(X[j]!==((m>>j)&1)*Math.abs(a-b))return false;
 return true;
}
for(const L of [1,2,4,8,16]){
 const P=new Set;
 for(let s=0;s<L;s++)for(let r=0;s+r<L;r++){
  let m=0;for(let j=0;j<=r;j++)if((j&r)===j)m|=1<<(s+j);
  P.add(m);
 }
 if(P.size!==L*(L+1)/2)throw Error("size");
 for(let m=1;m<1<<L;m++){
  if(test(L,m,3,1)!==P.has(m)||!test(L,m,2,1))throw Error([L,m]);
 }
}
```

This joins the [dyadic zero-insertion result](https://github.com/eliottcassidy2000/math/blob/96ad7679b37cf0d08e41ef25e0a4f092ab829db7/research/fermat-gilbreath-dyadic-nonlinear-zero-insertion-deck-height.md), the [ordered deck observer](https://github.com/eliottcassidy2000/abstract-structures/blob/75d6a673fcd22d55d1a090eff1eed7fba3497131/abstract-concepts/gilbreath-ordered-gap-deck-exact-pascal-observer.md), and the [older toothpick numeration mechanism](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15). These are statements about arbitrary height tapes. They do not make the prime-2 leading column or its hypothetical heights behave like a freely chosen block mask.
