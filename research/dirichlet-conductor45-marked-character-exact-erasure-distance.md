# Modulus 45: erasing all witnesses to one marked character

The [Ferrers budget](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md) preserves *some* conductor-pure vector. The [Smith normalization](https://github.com/eliottcassidy2000/math/blob/25ecafafefa98b3e40c4c8a11a0107a10c26e786/research/hardy-dirichlet-grh-native-conductor-smith-normalization.md) measures a different issue, integral reachability. Here a **single prescribed primitive character** is the readout: a witness is a pure vector supported on surviving ports whose pairing with that character is nonzero. This does not isolate that character from other sectors or assert any negative Weil direction.

## Exact marked erasure distance

On two prime axes, orient every edge of the bipartite support from rows to columns. The pure port space is the cycle kernel of the signed incidence matrix. A character or other functional w is invisible to that kernel exactly when its edge values agree with a potential difference on the surviving edges. This follows by taking the annihilator of the incidence kernel, or simply integrating along a spanning forest and testing the non-tree edges. Hence the exact number of adversarial erasures required to blind w is its minimum Hamming distance to the space of potential differences. Over the complex numbers a row-plus-column matrix is the same space. Disjoint CRT grids add their erasure distances. This is the marked analogue of the old [cycle pressure read](nemenyi-mac-lane-global-pressure-monodromy.md): the correct question is which named period is lost, not merely how many cycle directions remain.

## The 45 board

There are two independent 3×4 grids: fix the class in units modulo 3, then vary the three lifts in units modulo 9 and the four units modulo 5. A primitive character of conductor 45 has a nontrivial cubic restriction to the first fiber and a quadratic or quartic restriction to the second axis. Thus up to a constant phase and permutations, in either grid the mark is the product a_i b_j, where a_i runs over 1,ω,ω² for ω a primitive third root, and b_j runs over +1,-1,+1,-1 or 1,i,-1,-i. Complex conjugation in the pairing has no effect on the distances.

**Quadratic mod 5.** For fixed row potentials, write M+ and M- for the highest multiplicities of the two multisets of row values obtained by subtracting the row potentials from +a_i and -a_i, respectively. If either multiplicity is three, the other is one because all a_i are distinct. Otherwise both are at most two. The two columns of each sign can be adjusted independently, so at most 2(M++M-)≤8 agreements are possible. Match all rows on the plus columns and one on both minus columns to attain eight. Exactly four erasures are needed per grid, eight across the complete board.

**Quartic mod 5.** Every four-cycle has nonzero period, a product of two nonzero differences. Any six-cycle uses three distinct columns and all three rows. Its period is a sum of three terms b_j times nonzero row-root differences, in Q(ω). Among three distinct elements of {1,i,-1,-i} exactly one of the real/imaginary types occurs just once. Since 1,i are independent over Q(ω), that type cannot cancel. Thus there is no balanced simple cycle at all (the grid has only three row vertices). The agreements of any potential are a forest; a spanning tree has six edges and always admits a potential. Exactly six erasures are needed per grid, twelve across the complete board.

**Consequences.** The marked quadratic read survives any seven erasures, and the marked quartic read survives any eleven. At eight erasures the board can still have a pure-space dimension of at least four while losing the quadratic read entirely. The unmarked Ferrers budget has no reason to see this split. This does not mean that a fixed bench of fewer ports attains the same marked robustness.

## Independent exact replay

Enumerate the 432 spanning trees of one grid, propagate potentials in Z[ζ₁₂], and count agreements. It suffices to check trees: if a maximum agreement graph is disconnected, shift the potential by a constant on one component to add an edge between components without losing any old agreements. The output is eight and six.
```js
function solve(bExp){
const ed=Array.from({length:12},(_,i)=>[Math.floor(i/4),3+i%4]);
const pow=Array.from({length:12},(_,i)=>{const v=Array(4).fill(0);if(i<4)v[i]=1;else if(i<6){v[i-2]=1;v[i-4]=-1;}else if(i<10)v[i-6]=-1;else{v[i-8]=-1;v[i-10]=1;}return v;});
const w=ed.map(([i,j])=>pow[(4*i+bExp[j-3])%12]);let tested=0,best=-1,wit;
for(let b=0;b<4096;b++){
 if(b.toString(2).replace(/0/g,'').length!==6)continue;
 const p=Array(7).fill(null);p[0]=[0,0,0,0];
 for(let lap=0;lap<6;lap++)for(let j=0;j<12;j++)if((b>>j)&1){const [u,v]=ed[j];if(p[u]&&!p[v])p[v]=p[u].map((x,k)=>x+w[j][k]);else if(p[v]&&!p[u])p[u]=p[v].map((x,k)=>x-w[j][k]);}
 if(p.some(x=>!x))continue;tested++;
 const score=ed.map(([u,v],i)=>p[v].every((x,k)=>x-p[u][k]===w[i][k]));
 if(score.filter(Boolean).length>best){best=score.filter(Boolean).length;wit=score;}
}
return {tested,best,erasures:12-best,support:wit.map((x,i)=>x?null:ed[i]).filter(Boolean)};
}
console.log(solve([0,6,0,6]),solve([0,3,6,9]));
```
