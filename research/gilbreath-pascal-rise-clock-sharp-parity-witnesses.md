# A rise clock is a small Pascal support test, not a raw parity census

[Euler's inverse-Pascal Hamming ball](https://github.com/eliottcassidy2000/math/blob/5050c7e1623ff71c0b1c5472530832637caaf69b/research/euler-gilbreath-defect-rise-clock-exact-iid-law.md) characterizes survival of a leftmost defect. Keeping the *named* Pascal coordinates gives a sharp count of how many binary observations can certify its death and a smaller witness for the actual long row-174 plateau.

Fix one diagonal, its starting bit B0, and leading height h. Let \(x_1,\ldots,x_s\) be the s parity inputs to the left of its rightmost starting-row bit. The successive toggles \(d_t=B_t+B_{t-1}\) in F2 satisfy
\[
d_t=\sum_{j=1}^{t}\binom{t-1}{j-1}x_j\pmod2.
\]
Indeed the contributions of x0 cancel and Pascal's rule gives the remaining coefficients. On any length s this transform is its own inverse: in zero-based indices it is the Boolean subset zeta transform \(P_{ij}={\bf1}\{j\subseteq i\}\), by the binary binomial identity. Its square counts intermediate submasks, giving zero except when i=j. The defect is guaranteed to die by s iff the toggle weight is at least \(k=2h-1+B_0\), provided it starts as the leftmost defect. This refers to the starting **binary row**, not to independent odd/even readings of consecutive primes.

## Arbitrary XOR probes: exactly k, even adaptively

A noiseless observer may ask an XOR of any chosen fresh x-coordinates at a cost of one. Whenever the actual toggle word has weight ≥k, choose k marked nonzero toggles and query their linear expressions. For necessity, follow the actual transcript of any strategy using q<k probes. They impose an affine linear system \(M d=w\) of rank ≤q on the toggle word. The right-hand side is a sum of at most rank(M) basis columns of M, giving a toggle word of weight at most q with the same transcript. Its inverse Pascal word is a surviving input. Adaptivity cannot fix this, because the witnesses agree on the complete actual branch. This is a lower bound in the unconstrained binary local model; additional arithmetic information excluding the low-weight words could reduce the requirement.

There is also a direct dyadic sufficient rule. The parity outputs \(x_{2^{j+1}}\) and \(x_{2^j}\) are the totals over the first \(2^{j+1}\) and \(2^j\) toggles, respectively. If their XOR is nonzero, the disjoint toggle block \((2^j,2^{j+1}]\) contains at least one toggle. Thus disjoint such blocks give separate witnesses, rather than just a high density of raw ones. In the same spirit a pair \(x_{m+1},x_{m+2^a+1}\), with \(m\) containing no bit a, differences the two subset ideals and reads the toggle positions carrying that extra bit and otherwise supported on m.

## The longest actual plateau needs five coordinates, not twelve

On [the first row-174 seam](https://github.com/eliottcassidy2000/math/blob/0f3d0457c0851eaf6b925d05648af1e2b8d672d1/research/gilbreath-row174-defect-transport-and-rise-clock.md), at prefix 5418153 the initial bit is one and the leading height is two. Over rows 174 to 186 the four toggle positions are 2,3,4,12. In the coordinate-only model, the **unique** minimum five-read witness takes
\[
(x_1,x_2,x_3,x_4,x_{12})=(0,1,1,1,0).
\]
The first four determine three toggles. The XOR \(x_4+x_{12}=1\) is the parity on toggle coordinates 9 through 12, so it proves a fourth without any of coordinates 5 through 11. The exact lower bound below enumerates all 299 weight-at-most-three toggle words and tests all coordinate masks against their inverse transforms. It certifies uniqueness, not just that this particular choice works. The four-XOR optimum above saves one report compared with individual coordinates.

The final plateau at prefix 5418163 starts with bit one and height one, has four steps and requires two toggles. Its three minimum coordinate witnesses are {1,4}, {2,4}, and {3,4}. The short-seam plateaus and the intermediate first-seam plateau each need one coordinate, because their leading defect dies at the next step. These are structural read budgets for the recorded parity diagonals, not new raw-gap or prime-check requirements for the existing certificate.

```js
const audit = (b)=>{
const s=b.length-1,h=b.slice(1).reduce((n,x,i)=>n+(!b[i]&&x),0),k=2*h-1+b[0];
const pop=x=>{let j=0;while(x){x&=x-1;j++;}return j;};
const pas=x=>{let a=0;for(let i=0;i<s;i++){let v=0;for(let j=i;;j=(j-1)&i){v^=x>>j&1;if(!j)break;}a|=v<<i;}return a;};
let t=0;for(let i=0;i<s;i++)t|=(b[i]^b[i+1])<<i;
const x=pas(t),B=[];for(let i=0;i<2**s;i++)if(pop(i)<k)B.push(pas(i)^x);
let best=Infinity,banks=[];for(let i=0;i<2**s;i++){let n=pop(i);if(n<=best&&B.every(y=>i&y)){if(n<best){best=n;banks=[];}banks.push(i);}}
return {b,s,h,k,t,x,best,num:banks.length,banks:banks.map(j=>Array.from({length:s},(_,i)=>i+1).filter(i=>j>>(i-1)&1)),B:B.length};
};
const A=audit([1,1,0,1,0,0,0,0,0,0,0,0,1]),B=audit([1,0,0,0,1]);
if(String(A.banks)!=='1,2,3,4,12'||A.num!==1||A.B!==299||
   JSON.stringify(B.banks)!=='[[1,4],[2,4],[3,4]]')throw Error("coordinate certificate");
```

Archive parallels: [pooled Latin carry reads](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md) distinguish a named coordinate from a pooled parity; [the twin-sandwich Pascal slices](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/research/hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md) explicitly separate binary convolution from integer difference; [the two-row shared-parent bound](https://github.com/eliottcassidy2000/math/blob/a67ce1d49aadcd9823c34a0f6b9055a7076be2d9/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) provides a separate example of preserving only the comparison that the observer needs.
