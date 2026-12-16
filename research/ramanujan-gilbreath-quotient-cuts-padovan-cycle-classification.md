# Padovan cycles enumerate the (1,3) quotient-wheel cuts

The [half-minus-one quotient-cut theorem](https://github.com/eliottcassidy2000/math/blob/becd20fbae24c5d326194790d3c6e3b1398889f6/research/gilbreath-half-minus-one-quotient-cuts-mixed-4513.md) reduces the largest full-mask obstruction banks to half-sets in the cyclic quotient G/⟨2,3⟩. When the two residual multipliers act by steps b and 3b, they have an exact two-tile classification. This is a synthetic-wheel statement, not an assertion that every legal quotient pattern survives a given prefix or that every quotient order occurs at a prime.

Let q be the quotient size, g=gcd(q,b), m=q/g. On each b-cycle write one bit per quotient slot, 1 if selected. At a chosen slot exactly one of its two successors (offsets 1,3) is chosen; at an unchosen slot exactly one of its two predecessors (offsets −1,−3) is chosen. Hence a four-bit window abcd must obey
```
a=1 implies b+d=1;     d=0 implies a+c=1.
```
This is the direct de Bruijn arc test on overlapping three-bit words. Two transient vertices disappear; the remaining graph has edges
```
001→010→101→011,   001→011,   011→110→100→001.
```
Every cycle visits 001. Between successive visits it has exactly one tile of length 4 or 6, and any cyclic concatenation yields a legal word. The crossing-edge count forces an equal number of selected and unselected slots separately on each component. Thus for a labeled b-cycle the count is
```
C_m = Σ_(4i+6j=m) [m/(i+j)] binomial(i+j,i).
```
Indeed counting a word with a marked occurrence of 001 gives (i+j) marks per word, while choosing a labeled start and ordered tile list gives m times the binomial coefficient. Therefore the full quotient has C_m^g legal cuts. In particular m must be even and at least four. For m=2n, the nonzero adjacency spectrum has squared eigenvalues given by roots of X³−X−1; equivalently the cycle determinant is 1−z⁴−z⁶. Hence C_(2n)=2ρ^n+o(1) with ρ the plastic constant. At m=12 the ten labeled cuts split into a period-four orbit and a period-six orbit, not ten unrelated patterns.

This is the circular version of the small-tile recurrence mechanism used in the June [Pascal–Pisot archive](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-pascal-slope-d-family-and-its-pisot-towers.md), not the same list of Pascal rows. The two legal return lengths become 2 and 3 after halving and produce the Padovan denominator.

## Recover the actual prefix census, without subset enumeration

Give each quotient slot a weight equal to the number of **distinct nonzero physical prefix residues** lying there. A legal cut is eligible exactly when its omitted slots carry total weight one, by the quotient-cut theorem. Weight the transition from state abc at slot i by Z^(weight(i)) if a=0, or 1 if a=1, working modulo Z². Take the trace of the ordered matrix product on each b-cycle, multiply across components, and extract coefficient Z. This counts the admissible banks exactly; the one deleted owner is then determined. Thus checking a ratio takes O(q) small-matrix arithmetic operations (not a bit-complexity assertion for the growing output). The replay independently recovers the **107 banks at 105 ratios** for p=4513. The polynomial weights keep the distinction between two distinct prefix addresses in one coset and one address revisited twice.

```js
const edges=[[1,2],[1,3],[2,5],[3,6],[4,1],[5,3],[6,4]];
function cutCount(W){
 let Z=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>[BigInt(i===j),0n]));
 for(const w of W){
  const Y=Array.from({length:8},()=>Array.from({length:8},()=>[0n,0n]));
  for(const [u,v] of edges){const s=u<4?w:0;if(s>1)continue;
   for(let i=1;i<=6;i++)for(let j=0;j+s<2;j++)Y[i][v][j+s]+=Z[i][u][j];
  }Z=Y;
 }
 return [0,1].map(j=>Z.reduce((s,r,i)=>s+r[i][j],0n));
}
function brute(W){let q=W.length,N=[0,0];
 for(let m=0;m<2**q;m++){
  const f=i=>m>>((i+q)%q)&1;
  if(W.every((_,i)=>f(i)?f(i+1)+f(i+3)===1:f(i-1)+f(i-3)===1)){
   const w=W.reduce((s,a,i)=>s+(1-f(i))*a,0);if(w<2)N[w]++;
  }
 }
 return N.map(BigInt);
}
for(let q=4;q<=14;q++){
 for(let t=0;t<=18;t++){
  const W=Array.from({length:q},(_,i)=>(i*i+7*i*t+t)%11<3?1+(t+i)%3:0);
  if(cutCount(W).join()!==brute(W).join())throw Error([q,W]);
 }
}
const p=4513,Q=12,M=Array(p).fill(-1);for(let j=0,x=1;j<p-1;j++,x=x*7%p){if(M[x]!==-1)throw Error("order");M[x]=j%Q;}
let nb=0n,nr=0;
for(let c=0;c<p;c++){
 let x=0,P=[x];for(let i=0;i<16;i++)P.push(x=(x+c+(i<8?1-i%2:5))%p);
 const W=Array(Q).fill(0);
 for(let a of new Set(P.map(y=>(y-x+p)%p)))if(a)W[M[a]]++;
 const n=cutCount(W)[1];nb+=n;nr+=+(n>0);
}
if(nb!==107n||nr!==105||cutCount(Array(12).fill(0))[0]!==10n)throw Error([nb,nr]);
```
