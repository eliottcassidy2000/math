# Two unit traces at a time give an optimal-order quartic bank with near-linear noise

December 12, 2026. [Prime-phase quartic sampling](https://github.com/eliottcassidy2000/math/commit/558c325777b211f788cbefd1b2c4817767862805) gives a linear noise scale with O(n²) reads, and [Euclid's cubic conditioning](https://github.com/eliottcassidy2000/math/commit/2326180f55a440837b12e54a8b1432032011e554) gives optimal-order reads with nearly square-root noise in a different model. A two-block exact filter gives both short read order and almost linear noise in the **real, sign-weighted skew quartic** model.

**Theorem.** For every fixed 0<ε<1 there exists a common nonadaptive bank of Θ(n²/log n) ordinary quartic traces of sign-weighted real skew tournament matrices, arranged in pairs. It recovers the labeled tournament modulo switching and reversal despite additive error ≤n^(1−ε) on good scalar readings. It corrects any prescribed fraction strictly below 1/2 of wholly corrupted **groups**, hence any prescribed fraction strictly below 1/4 of wholly corrupted **individual** readings regardless of their positions. There is no efficient decoder claim; the lower bound on read order applies even to noiseless adaptive decoding in this discrete sign-weight family.

## Filter and freeze

Partition vertices into U and W and give independent Rademacher signs to all unordered edges. Let T(t) be tr(A⁴), where t∈{−1,+1} multiplies the internal W-edges. Take
```
B = [T(+)−T(−)]/2.
```
A closed walk crosses between the two blocks an even number of times. Its length is four, so the two internal counts have the same parity. Flipping only W therefore selects exactly the walks with odd counts of both types of internal edges. Nonsimple length-four walks have only even edge multiplicities. A surviving simple cycle has two vertices per block and exactly one edge internal to each. In particular, after freezing all signs except those internal to W, the difference of B for two tournaments, divided by 16, is a linear form in independent W-edge signs. Its coefficient for xy in W is a bilinear polynomial in the independent sign vectors from x and y to U. For a differing cycle x,a,b,y,x the monomial with cross-edge signs on xa and by occurs once and has coefficient of absolute size one after freezing the internal U signs. Other ordered pairs (a,b) have different cross-edge monomials.

## A witness in the large block forces coefficients everywhere in the small block

For an inequivalent pair fix one differing four-cycle with vertex set Q, which exists by the [full-cycle separation theorem](https://github.com/eliottcassidy2000/math/commit/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6). When Q⊂U, every W-edge xy has at least one differing cycle of the form x,a,b,y,x with a,b in Q. Otherwise normalize the sign ratio at root x to +1. Vanishing of all these comparisons says ρ_ab ρ_by=1 for every ordered distinct a,b∈Q, so all the ρ_ay are a single sign, and so are all internal ρ_ab. Then all the four-cycles of Q have ratio +1, a contradiction.

Condition on the internal U signs. A nonzero bilinear coefficient polynomial is nonzero with probability at least 1/4: expose all but the two coordinates in one of its nonzero cross monomials; on those four assignments the product term cannot vanish identically. Exposing a whole vertex's W-to-U sign vector changes the number of nonzero coefficients by at most |W|−1. [Bounded differences](https://doi.org/10.1017/CBO9781107359949.008) therefore gives at least a constant times |W|² nonzero coefficients except with probability exp(−Ω(|W|)). Coefficients are integers. The [linear Littlewood–Offord bound](https://www.renyi.hu/~p_erdos/1945-04.pdf) now bounds the conditional probability of lying in any interval of length O(R+1) by O((R+1)/|W|). For completeness, after absorbing signs into the random variables, a subinterval shorter than two contains an antichain of subsets of the active coordinates, and Sperner's bound gives O(1/|W|) for it.

## A simultaneous bank

Choose W uniformly of size floor(n^(1−ε/2)), use R=n^(1−ε), and repeat with independent partitions and signs. A fixed witness Q meets W with probability at most 4|W|/n. Adding the three failure probabilities proves that a fixed pair has |ΔB|≤2R with probability O(n^(−ε/2)) in one group. Good individual readings induce group error at most R by the displayed filter. For any fixed δ>0 and N groups, the probability a fixed pair has δN unseparated groups is at most 2^N [O(n^(−ε/2))]^(δN). The number of pairs is exp(O(n²)), so N=O_(ε,δ)(n²/log n) suffices by a union bound. More than 2b+s mutually separated groups gives unique recovery against b arbitrary bad groups and s erased groups. This implies the fractions stated above; counting scalar corruptions as groups is deliberately worst-case and does not give a half-scalar fraction.

Each exact scalar trace is an integer of magnitude at most n⁴, so it conveys O(log n) bits. There are 2^(binom(n,2)−n) labeled switching-and-reversal classes, giving the stated lower order even adaptively. No prime tags or Schanuel are used.

## Replay

The finite code tests 511, 999, 999 normalized nontrivial ratios at n=6,7,8 respectively, verifying the witness-to-every-small-edge claim. It also checks the two-trace filter directly against matrix expansion at each size. The asymptotic probability and bank-size proof is independent of these checks.

```js
function verify(){
const verify=[];
for(let n=6;n<=8;n++){
 const E=Array.from({length:n},()=>Array(n).fill(-1));let m=0;
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)if(a!==1||b!==2)E[a][b]=E[b][a]=m++;
 const loops=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)loops.push([a,b,c,d],[a,b,d,c],[a,c,b,d]);
 const edge=(word,a,b)=>E[a][b]<0?1:((word>>E[a][b])&1)?-1:1;
 const diff=(word,c)=>c.reduce((p,u,i)=>p*edge(word,u,c[(i+1)%4]),1)<0;
 const N=n===6?1<<m:1000;
 for(let i=1;i<N;i++){
  const word=n===6?i:((Math.imul(i,1664525)+1013904223)&((1<<m)-1))||1;
  const witness=loops.find(c=>diff(word,c)); if(!witness)throw Error("missing witness");
  const U=new Set(witness);
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)if(!U.has(x)&&!U.has(y)
   &&!witness.some(a=>witness.some(b=>a!==b&&diff(word,[x,a,b,y]))))throw Error("no coefficient");
 }
 const U=new Set([0,1,2,3]);
 const A=(i,j,s,t)=>i===j?0:(i<j?1:-1)*edge(513,i,j)*(U.has(i)&&U.has(j)?s:!U.has(i)&&!U.has(j)?t:1);
 const trace=(s,t)=>{
  let q=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++)
   q+=A(a,b,s,t)*A(b,c,s,t)*A(c,d,s,t)*A(d,a,s,t);return q;
 };
 let expected=0;
 for(let x=4;x<n;x++)for(let y=x+1;y<n;y++)for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(a!==b)
  expected+=8*A(x,a,1,1)*A(a,b,1,1)*A(b,y,1,1)*A(y,x,1,1);
 if(expected!==(trace(1,1)-trace(1,-1))/2)throw Error("filter");
 verify.push(N-1);
}
return verify;
}
console.log(verify());
```
