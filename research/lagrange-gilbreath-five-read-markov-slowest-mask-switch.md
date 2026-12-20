# The five-read Markov terminal bank switches its slowest mask

[Weil's transfer formula](https://github.com/eliottcassidy2000/math/blob/97c3264e3b58f9e129d1707c2c74e4acda563d95/research/weil-terminal-gilbreath-markov-bridge-exact-rates.md) reduces the worst-endpoint decay rate to a maximum over named masks. [Cauchy's grouped-word argument](https://github.com/eliottcassidy2000/math/blob/e0d72e9763db830487fba31c79226eb10efb3079/research/cauchy-gilbreath-markov-full-bank-singleton-spectral-rate.md) settles the full bank. A proper bank need not be governed by its smallest supported mask.

Take exactly five terminal reads, so the low block has length eight. Write λ∈(0,1) for the nontrivial eigenvalue of a strictly positive two-state Markov transition matrix, and μ for its stationary sign mean. The slowest mask (up to cyclic rotation and complement) changes at

    |μ| = λ(1+λ)/(1−λ³).

Below that threshold a pair of opposite selected sites, represented by 00010001, maximizes the transfer radius. Above it a contiguous half-block, represented by 00001111, maximizes it. At equality both work. If the threshold is at least one, only the opposite-pair side is reachable for a positive chain.

## Proof

The five Pascal rows are the submask rows of low indices 3,4,5,6,7. Their span consists of 32 masks: two constants, eight masks of weight two or six (the four opposite pairs and their complements), and 22 masks of weight four. The grouped length-four run belongs to the bank (the submask row at 3), and maximizes trace among all weight-four words by the grouped-word argument. For completeness, in the reversible gauge write the two matrices as A=λI+(1−λ)uuᵀ and B=λI+(1−λ)vvᵀ. Expand a word over subsets of selected rank-one factors. A subset that uses both letters contributes μ raised to its even number of circular changes, so its contribution is no larger than with the same selected counts in grouped runs. All coefficients in the expansion are nonnegative. Products have the same positive determinant λ⁸, so the largest nonnegative trace gives the largest spectral radius. Indeed the expansion has nonnegative trace on every word.

Put s=μ². The grouped trace is G=2λ⁴+s(1−λ⁴)². The opposite pair has transfer cyclically equal to (A³B)², hence trace T=(λ+λ³+s(1−λ³)(1−λ))²−2λ⁴. Subtracting factors the comparison:

    T−G = (1−s) [ λ²(1−λ²)² − s(1−λ)²(1−λ³)² ].

Since s<1 this yields the stated boundary. For example P with rows (9,1),(4,6), in units of tenths, chooses the opposite pair; replacing the second row by (6,4) chooses the half-block. Their respective integer-scaled winning traces are 48,730,625 and 51,817,225.

## Small exact replay

```js
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
let W=[0];
for(let t=3;t<8;t++){let m=0;for(let j=0;j<8;j++)if((j&t)===j)m|=1<<j;W.push(...W.map(w=>w^m));}
const wt=w=>w.toString(2).replace(/0/g,"").length;
if(String(W.filter(w=>wt(w)===2))!=="17,34,68,136"||W.filter(w=>wt(w)===4).length!==22||new Set(W).size!==32)throw Error("mask bank");
for(const [b,winner,expect] of [[4,17,48730625],[6,15,51817225]]){
 const p=[9,1,b,10-b],q=[9,-1,-b,10-b];
 function trace(w){let m=[1,0,0,1];for(let j=0;j<8;j++)m=mul(m,(w>>j&1)?q:p);return m[0]+m[3];}
 if(trace(winner)!==expect||Math.max(...W.filter(w=>w!==0&&w!==255).map(trace))!==expect)throw Error("switch");
}
```

This is an exact transition in the residue-chain proxy. It does not assert Markov structure or any mixing rate for the actual consecutive-prime residue sequence.
