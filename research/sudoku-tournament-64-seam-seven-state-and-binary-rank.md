# Two 64-state charts with an exact three-column seam

The [mod-9 polynomial shadow](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) leaves four states per residue class r for a column: the clean permutation P of the three symbols r+3t, or the three possible triplicates T₀,T₁,T₂. These are multisets, not ordered columns. The [size-five chart](https://github.com/eliottcassidy2000/math/blob/4806a6f12a490f8575dbd50cd0ef4d3645ea91bb/research/two-64-cubes-paley-27-cubic-discriminant.md) has six free chords after naming the Hamilton spine. Group them into the three opposite pairs on the four-slot chart, and name a first and second edge in each pair. Write P,T₀,T₁,T₂ as 00,10,01,11. Then the first bits of the three pairs name a row of an 8×8 binary matrix, and the second bits name a column. For any collection of states, mark exactly those 8×8 cells. A lone state is a cell, not an arbitrary 8×8 binary matrix; the latter describes a subset of the 64 cells. The mapping is framed, not an unmarked tournament invariant.

## The exact seam and the least additive clock

Suppose three such shadow columns are to form a stack. For each r the total across its columns must include each r+3t exactly three times. The three local states must be either (P,P,P) or a permutation of (T₀,T₁,T₂). To see this, if k of the columns are clean, their total contributes k of each symbol, and each repeated color adds exactly 3 to that color. Hence k is 0 or 3. This is the exact symbol-inventory seam, not a replacement for the horizontal rows-and-boxes constraints.

With the two-bit encoding over F₂², zero XOR is necessary but insufficient: (P,T₀,T₀) also has zero XOR. Instead use the additive check
```
P ↦ 0,    T₀ ↦ 1,    T₁ ↦ 2,    T₂ ↦ 4         (mod 7).
```
These are the only two types of zero-sum triples. The all-distinct positive triple gives 7, no one or two positives sum to 7, no all-equal triple is zero, and no doubled value plus a distinct color is divisible by 7. Modulus 7 is **smallest among finite abelian additive groups with one statewise read per column**, with the receiving test depending only on the sum. Translate labels to take P to 0, so that 0 must be accepted. The lower bound does not require the two valid sum types to have the same sum. The encoding must be injective: replacing one state in (P,P,P) or in a distinct triplicate triple by a same-labeled different state would give a false positive. No nonzero label can have order 2 or 3, by (P,T,T) and (T,T,T), and no pair can be negatives, by (P,Tᵢ,Tⱼ). Among groups of order at most 6, orders 4 and 6 have at most two elements not killed by 2 or 3; at order 5, any three nonzero elements contain an opposite pair. The smaller orders fail immediately. In Z/7, the chosen palette S takes one from each opposite pair. For a∈S, the forbidden triple (a,a,−2a) excludes −2a from S, so 2a∈S. Thus S is one of the two doubling orbits, {1,2,4} or its negative, and the two valid triple types do in fact have the same sum. Doubling cycles the three triplicate labels and halving reverses that cycle, giving an exact shared action with the size-7 odd Collatz table's halving operation, not a Collatz orbit on Sudoku columns. An arbitrary transposition of the three colors is not a linear automorphism of this marked Z/7 encoding.

## A separate 64→27: the rank of the join reads

For a fixed residue class, the 4×4 compatibility matrix of the first two columns is C=diag(1,J₃−I₃): clean can be followed only by clean, and a triplicate only by a different triplicate. Every compatible pair has a unique third state. Thus the full 64×64 compatibility matrix in the three named pairs is C⊗C⊗C. It has **343** ones, counting both ordered pairs admitting completion and completed ordered triples. This is the 64×64 join matrix, not the 8×8 surface used to address each individual column.

Over characteristic zero, C has eigenvalues 1,2,−1,−1 and rank 4; over F₂ its rank is 3 because the three triplicate rows sum to zero and any two remain independent. Hence the exact full join matrix has rank **64 in characteristic zero and 27 modulo 2**. This yields a sharp linear barrier: an exact bilinear report of join existence over F₂ requires and suffices with 27 features per column, by rank factorization. Directly, one feature carries P and two carry triplicate color, with the two-dimensional alternating form detecting unequal nonzero colors. Tensor the three 3-feature descriptions. The 27 here is a rank, not the number of states of the [earlier pair-weight quotient](https://github.com/eliottcassidy2000/math/blob/4806a6f12a490f8575dbd50cd0ef4d3645ea91bb/research/two-64-cubes-paley-27-cubic-discriminant.md). Indeed 01 and 10 have the same old pair weight but differing compatibility with 01; forgetting which symbol is tripled prevents exact seam recovery.

This construction uses the archive's [framed two-tiling dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), [signed odd tables](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md), and the mod-9 shadow. It neither changes the verified [Sudoku solver](https://github.com/archie-mckenzie/subexponential-sudoku) nor asserts that these constraints characterize Sudoku without the other checks.

### Small replay
```javascript
const H=[0,1,2,4], valid=(a,b,c)=>[a,b,c].every(x=>x===0) ||
  [a,b,c].every(Boolean) && new Set([a,b,c]).size===3;
for(const a of H) for(const b of H) for(const c of H)
  if(((a+b+c)%7===0)!==valid(a,b,c)) throw Error("mod-7 seam");
const ok=(a,b)=>a===0 ? b===0 : b!==0&&a!==b;
let rows=Array.from({length:64},(_,x)=>Array.from({length:64},(_,y)=>
  [0,2,4].every(k=>ok(x>>k&3,y>>k&3))?1:0));
if(rows.flat().reduce((a,b)=>a+b)!==343) throw Error("mass");
let r=0;
for(let j=0;j<64;j++){
  let i=rows.findIndex((a,k)=>k>=r && a[j]);
  if(i<0) continue;
  [rows[i],rows[r]]=[rows[r],rows[i]];
  for(let u=r+1;u<64;u++)if(rows[u][j])for(let v=j;v<64;v++)rows[u][v]^=rows[r][v];
  r++;
}
if(r!==27) throw Error("rank");
```
