# In a binary Gilbreath cone, the first turn prices one ascent

Use the binary tail of the [five-bit upper toll recurrence](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761fa2683f4f/research/gilbreath-five-bit-six-reads-through-five-million.md). A step from a true height 0 to 1 consumes one unit of half-slack. All true heights in this note are binary and update by XOR. The result gives an exact screen for a marked zero source and a marked unit apex, not a statistical assumption about prime gaps.

## The exact corridor

Fix a triangular cone of n steps whose apex is 1. Each 1-cell has exactly one 1-parent, so there is a unique all-one path from the top row to the apex. Write a for its top column. This is the only zero-ascent source. Read that path in the forward direction; let L≥1 be the length of its first straight run. If it initially stays in column a, precisely the top zero sources a+1,…,a+L can reach the apex with one ascent. If it initially steps left, precisely a−1,…,a−L can do so.

**Zero-cone lemma.** An all-zero path segment of k steps forces the entire backward cone of height k at its last zero cell to be zero. When a contiguous interval of children all equals zero, their shared row of parents is constant. The zero on the path identifies that constant. Induct backward, enlarging the interval one cell per row. This is the exact zero-path version of the [tower viewpoint](https://arxiv.org/html/2607.08712v1#S3.SS3).

**Necessity.** From a top zero, a path with one ascent must be zeros until the first rise and then ones all the way to the apex. The rise enters the unique 1-path, say at depth r. The zero sibling of the chosen 1-parent must have a fully zero top interval by the lemma. Its top interval and the 1-parent's top interval overlap in all but one of their cells. The marked ancestor a is 1 and lies in the latter, so it must be that unique endpoint outside the zero interval. The 1-path from a to the parent must therefore be straight and continue in the same direction up to depth r. The zero-sibling interval is exactly the first r top positions beside a on that side.

**Sufficiency.** During a straight initial run of r steps, the r straight difference readings are all 1 and the initial source is 1. Inverting the unit triangular Pascal system on this edge shows that the r adjacent top bits on the added side are all zero (equivalently, subtract the unique corner impulse). Every one of them goes through that full zero subcone, then up to the unit path at step r. Their union for r≤L gives exactly the stated interval. The straight-run rule is needed: having a zero adjacent to the marked 1 is not sufficient if it is on the wrong side. For instance top 0100 and the height-three apex give source 0 a minimum of two ascents.

For half-slack threshold 2, a zero source can contribute a positive residual to a unit apex exactly on this interval. If its amount is only 1 it can never contribute, because it needs at least one ascent. Amounts ≥3 and zero apices are not classified by the interval rule. Importantly, the screen reads the actual binary slice and the marked lineage, not a fresh fair surrogate.

## Fair control: exact marked-source counting

On a uniformly random top row conditioned on apex 1, the all-one path is exactly a uniform n-step left/stay word. Indeed for any particular path, the n+1 path heights are n+1 independent linear forms: reversing the path expands support by one extreme position of coefficient 1 at each step. Equivalently the rows have strictly increasing degrees and a nonzero extreme coefficient in every expanded interval. The all-one equations select exactly one top word per path. Distinct path words select distinct top words by uniqueness of the 1-parent. Hence a has the binomial law, and Pr(L≥k)=2^(1−k) for 1≤k≤n. This is an exact geometric tail on the number of zero sources reaching with one ascent.

For a fixed marked column j, conditional on the unit apex, its chance of being a zero source with one-ascent access is exactly
```
( binom(n,j−1) + binom(n,j+1) ) / 2^n .
```
For a<j the first j−a steps must stay in column; after this there are binom(n−j+a,a) choices. Summing by the hockey-stick identity gives binom(n,j−1). Reflection gives the other summand. The chance of being the zero-ascent unit source is binom(n,j)/2^n. Thus the fair per-source probability is O(n^−1/2) uniformly, and long candidate intervals are exponentially rare under fair bits. Neither assertion transfers automatically to consecutive primes. The appropriate arithmetic target is an estimate for the actual *named unit lineages* and their first straight runs at hot collars, not another readout code or an unmarked histogram of zero and one heights.

Archive link: the [curried Pascal boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) distinguishes a full response from a single endpoint; here a first-turn label recovers the entire relevant marked source interval, whereas even knowing the unit ancestor and the apex does not pick the side. A length-n all-one path is a specific response, not a claim of independence for two paths in the same cone.

## Replay

All top rows through depth 13 were compared with the full minimum-cost dynamic program; 212,992 marked-source comparisons have unit apex, and the three exact counting formulas are checked.
```js
function choose(n,k){let a=1;if(k<0||k>n)return 0;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;}
let cases=0;
for(let n=1;n<=13;n++){
 const anchored=Array(n+1).fill(0),zero=Array(n+1).fill(0),length=Array(n+1).fill(0);let ones=0;
 for(let x=0;x<1<<(n+1);x++){
  const top=Array.from({length:n+1},(_,j)=>x>>j&1), rows=[top];
  let d=top.map((_,j)=>top.map((__,i)=>i===j?0:1000));
  for(let r=0;r<n;r++){
   const g=rows.at(-1);
   d=d.slice(1).map((a,j)=>a.map((v,i)=>Math.min(v+(g[j+1]<g[j]),d[j][i]+(g[j]<g[j+1]))));
   rows.push(g.slice(1).map((v,j)=>v^g[j]));
  }
  if(!rows[n][0])continue;ones++;
  let j=0,moves=[];
  for(let r=n-1;r>=0;r--){const b=rows[r][j]?0:1;j+=b;moves.push(b);}
  moves.reverse();
  let L=1;while(L<n&&moves[L]===moves[0])L++;
  const k=moves[0]?-1:1;anchored[j]++;length[L]++;
  for(let i=0;i<=n;i++) {
   if((d[0][i]===0)!==(i===j))throw Error('anchor');
   if(!top[i]){
    const expected=(i-j)*k>=1&&(i-j)*k<=L;
    if((d[0][i]===1)!==expected)throw Error('reach');
    zero[i]+=+expected;
   }
   cases++;
  }
 }
 if(ones!==2**n)throw Error('apices');
 for(let j=0;j<=n;j++)if(anchored[j]!==choose(n,j)||zero[j]!==choose(n,j-1)+choose(n,j+1))throw Error('count');
 for(let j=1;j<=n;j++)if(length[j]!==2**(n-j+(j===n?1:0)))throw Error('run');
}
console.log(cases);
```
