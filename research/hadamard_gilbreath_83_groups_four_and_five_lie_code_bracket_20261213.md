# The 83-group audit: one remaining binary code question

Start from [the exact adaptive audit theorem](https://github.com/eliottcassidy2000/math/commit/e5c6de514753984b02f23fc36879372fbb43e0ce): the number of reads is n_2(q,e+1)+e for q hits and e adversarial replies, under the specified verified-binary linear-query model.

For q=83 and distance five, n_2(83,5) is either 96 or 97. Sphere packing rules out length 95 (and by appending zero coordinates also all shorter lengths): 1+95+binom(95,2)=4561>2^(95-83)=4096. The [published code table at length 96](https://www.codetables.de/BKLC/BKLC.php?k=83&n=96&q=2) lists bounds 4 and 5, and [length 97 has a distance-five construction](https://www.codetables.de/BKLC/BKLC.php?k=83&n=97&q=2). We do not decide length 96 here.

**Explicit implementation without a table dependency.** In GF(128) with polynomial x^7+x+1, use 97 parity-check columns (a,a^3), a=1,...,97 in the polynomial-basis integer representation. They have rank 14, and all 4,754 sums of zero, one, or two distinct columns differ. This directly certifies a dimension-83 distance-five bank; a generator of its kernel reads the 83 group bits. The identity a^3+b^3=(a+b)^3+ab(a+b) also proves injectivity analytically: append a=0 to the point list to treat singleton sums as pair sums, and any distinct pair is recovered from its sum and product. The polynomial is irreducible (all nonzero residue polynomials have 127th power 1, verified in the replay). For five lies the exact code inequality is n_2(83,6)=n_2(83,5)+1: one parity extension yields distance six, and puncturing a distance-six code preserves dimension and leaves distance at least five.

**Numerical consequence.** The adaptive optimum with four lies is 100 or 101; with five lies it is respectively 102 or 103. Both are governed by the same open-to-this-note [96,83,5] feasibility decision. Equivalently, can a binary affine Sidon set of size 97 fit in F_2^13? For this correspondence see [Czerwinski and Pott](https://www.aimsciences.org/article/doi/10.3934/amc.2023054). None of this removes the assumption that the prime row is already binary.

## Replay

```js
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&128)a^=131;}return c;}
const order=new Set(Array.from({length:127},(_,a)=>a+1).map(a=>mul(a,Array.from({length:126},()=>a).reduce(mul,1))));
const cols=Array.from({length:97},(_,i)=>{const x=i+1;return x|(mul(mul(x,x),x)<<7);});
const S=new Set([0]);const add=x=>{if(S.has(x))throw Error("duplicate");S.add(x);};for(let i=0;i<97;i++){add(cols[i]);for(let j=0;j<i;j++)add(cols[i]^cols[j]);}
const piv=Array(14).fill(0);let r=0;for(let x of cols){for(let j=13;j>=0&&x;j--)if(x>>j&1){if(!piv[j]){piv[j]=x;r++;break;}x^=piv[j];}}
console.log({order:[...order],rank:r,count:S.size,columns:cols.length});
```
