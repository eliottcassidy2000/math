# One wrapped defect gives the exact Gilbreath-model rate at almost every cap

Continue [Littlewood's inverse-cap upper bound](https://github.com/eliottcassidy2000/math/blob/f21c9ea799d87c7309c53bf90eb0f0c67a3fd4b3/research/littlewood-gilbreath-001-markov-sharp-inverse-cap-gap.md) and [Riemann's dyadic periodic theorem](https://github.com/eliottcassidy2000/math/blob/09dc937cb7e222db1729b57a942b2b7a7aa5d067/research/riemann-gilbreath-finite-memory-pascal-periodic-rate.md). The preferred responses to 00,01,10,11 are 1,0,0,0, with probability p>1/2. Set K=M−2, r=(1−p)/p, and let W be the first power of two with floor((2W−2)/3)>K. Use W≥4 below. The all-preferred word in that aligned block is impossible, giving Littlewood's bound rho_M≤p r^(1/W).

**Result.** Put W=3q+1 or 3q+2. The bound is attained whenever K≥q in the first case or K≥q+2 in the second. There are at most two unresolved integer allowances at the bottom of each dyadic band. In particular the inverse-cap gap has no single leading constant: the accumulation set of
```
K log(p/rho_M) / log(p/(1−p))
```
is exactly [1/3,2/3]. This is for one boundary spike in a binary background, not actual prime gaps.

## Two one-defect tapes

A period-W word is admissible iff its length-W left Newton column has at most K ones. The following formulas use the Pascal transform G(x) → (1+x)^(-1)G(x/(1+x)) in F₂[[x]]. For coefficients below W we can use any infinite generating series that has the desired first W symbols.

- For W=3q+1 put ones at 3,6,…,3q and zero elsewhere. The only unusual circular gap between successive ones is one gap of four rather than three. The extra zero beyond a preferred zero pair is the one nonpreferred bit. The series x³/(1+x³) is fixed by the Pascal transform, so the first W Newton bits have exactly q ones.
- For W=3q+2 put ones at 0 and 2,5,…,3q−1. The only unusual gap is the gap of two from 0 to 2, so the second one is emitted instead of the preferred zero. The series 1+x²/(1+x³) transforms to 1/(1+x)+x²/(1+x+x²). Its ones below W are at 0,1 and 4,7,…,3q+1, giving q+2 charges. Take q≥2 here, as W≥4 implies W≥8 in this class.

All other emissions on each cyclic tape are preferred, including at the closing seam. Repeating the tape preserves the entire Pascal charge by Lucas, so the cyclic probability gives rho_M≥p r^(1/W) at the stated budgets.

## The log-periodic gap

The lower endpoint of the band for W is floor((W−2)/3) and the upper is floor((2W−2)/3)−1. The explicit tapes miss only the first allowance at W=1 mod 3 and the first two at W=2 mod 3. On the remaining allowances the normalized gap is exactly K/W, accumulating throughout [1/3,2/3]. Even on the omitted allowances Littlewood's upper probability bound makes the normalized gap at least K/W. The same one-defect construction at period W/2 fits those omitted caps for all sufficiently large W: its charge is at most W/6+2, while the allowance is W/3+O(1). It therefore gives normalized gap at most 2K/W=2/3+O(1/W) there. This proves the complete accumulation statement without deciding the finitely many seam cases in each band.

## Integer replay of the two witnesses

```js
for(let W=4;W<=1024;W*=2){
 const q=Math.floor(W/3), c=W%3;
 const w=Array.from({length:W},(_,j)=>c===1?+(j>0&&j%3===0):+(j===0||j%3===2));
 let defects=0;
 for(let j=0;j<W;j++)defects+=+(w[j]!==+(w[(j+W-2)%W]===0&&w[(j+W-1)%W]===0));
 const d=w.slice();let charge=0;
 for(let n=W;n>0;n--){charge+=d[0];for(let j=0;j<n-1;j++)d[j]^=d[j+1];}
 if(defects!==1||charge!==(c===1?q:q+2))throw Error("wrap witness");
}
```
