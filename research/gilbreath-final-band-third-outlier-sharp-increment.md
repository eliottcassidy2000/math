# A third parity exception can save at most three eighths of the paired lanes

On the punctured final band model of the [sharp second-exception result](https://github.com/eliottcassidy2000/math/blob/a961375b23c37f867494e65a8f3a4c69f2729825/research/gilbreath-final-band-sharp-two-outlier-synergy.md), write P=2^d with d≥3 and let C_t be the least raw edit cost with at most t exceptions. The exact sharp gain for a third exception is
```
max (C_2−C_3) = 3P/8.
```
At P=1024 that is **384**, versus 511 for a second exception. The only target words with three monomials at that maximal distance from the two-exception code are XORs of three distinct singleton bits. This classifies the nearest three-exception targets for extremizers, not all original tapes that can use such a target. More generally **no later exception can save more than 3P/8** by itself. These are deterministic bounds for the synthetic paired-lane model, not attained gains on actual prime data.

## Reduce an arbitrary tape to a codeword

Off lane zero, the cost is Hamming distance to Boolean functions that are XORs of at most t address monomials (including the constant monomial). If y has a closest t+1-exception target c, the triangle inequality gives C_t(y)−C_(t+1)(y)≤C_t(c). Conversely a target c itself attains that gap. Thus the maximum gain is exactly the largest distance from a t+1-term target to the t-term code.

If a target uses a monomial of degree at least two, dropping it costs at most P/4. Otherwise its distinct terms are single bits and possibly the constant. A triple containing the constant is 1+x_i+x_j, which the single monomial x_i x_j approximates at cost P/4−1: only the charged part of the 00 subcube is wrong. For t≥3 in the remaining cases one can replace three singleton terms by their triple product, leaving at most t terms. The difference depends just on those three bits and has weight 3P/8. Thus it suffices to price a parity of three bits against the two-term code.

## Exact nearest distance for three named bits

Let y be parity on a set S of three distinct digits. On the unpunctured cube it is balanced. For a monomial supported on the upset U_A, the sum of the signs (−1)^y on that upset is zero unless A contains S, when it is −|U_A|. If a trial target is one monomial, it can improve over zero by at most |U_S|=P/8. For a trial XOR of two nonconstant monomials, its improvement is the negative of the signed sum on their symmetric difference:
* If neither contains S, the individual signed sums are zero, while subtracting twice the intersection gives a nonnegative signed sum. There is no improvement.
* If only one contains S, the improvement is at most its support size, again at most P/8, since the overlap cannot improve the score.
* If both contain S, the symmetric difference is contained in U_S, so again the same bound holds.

All of these trials and y vanish at lane zero; puncturing changes none of their distances. A trial containing the constant is the complement of zero or of a monomial. Its unpunctured distance is at least P/2 because every single monomial has nonnegative correlation with y in signed-count form; puncturing can save at most one. Since P/2−1≥3P/8 for P≥8, such trials do not beat the proposed minimum. The single triple-product monomial attains it (one of the four odd parity assignments is 111). This proves both sharpness and the classification of maximizing three-term targets.

## Replay

For d=3,4,5 the exhaustive replay gives maximum costs 3,6,12 and 1,4,10 maximizing triple targets, respectively. The proof covers every d≥3.
```js
const pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
for(let d=3;d<=5;d++){let P=1<<d,M=Array.from({length:P},(_,i)=>{let z=0n;for(let x=1;x<P;x++)if((x&i)===i)z|=1n<<BigInt(x);return z});let C=new Set([0n,...M]);for(let i=0;i<P;i++)for(let j=0;j<i;j++)C.add(M[i]^M[j]);let best=0,T=[];
for(let i=0;i<P;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){const v=M[i]^M[j]^M[k];let t=P;for(const g of C){t=Math.min(t,pc(g^v));if(t<best)break;}if(t>=best){if(t>best){best=t;T=[];}T.push([i,j,k]);}}
text({d,best,count:T.length,first:T.slice(0,16)});}

```
A real prime tape may be far from these three-bit parity targets. The theorem supplies a worst-case edit ceiling, not a probability or a prime-gap estimate.
