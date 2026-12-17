# Pascal reserve folding keeps the original suffix, not its density proxy

[Weil's fixed-original-weight law](https://github.com/eliottcassidy2000/math/blob/be72d4bad3ada6ec22b00df7e98f935655b63266/research/weil-gilbreath-reserve-fixed-untransformed-tail-weight.md) distinguishes density before the Pascal inverse from density after it. The [covering-radius fold](https://github.com/eliottcassidy2000/abstract-structures/blob/2b2e0ac88d191b32c1ecf77a65958ff4d9e503bc/research/gilbreath-pascal-reserve-exact-dyadic-covering-radius.md) preserves distance in target coordinates. In original coordinates it preserves the **entire ordered syndrome suffix**, not merely its parity or weight. This gives exact matched-original-density formulas at many nondyadic horizons.

Let N be dyadic, k<N, g=N−k, and write Δ=I+S for the zero-padded difference. For an original binary suffix b of length g, define R_(N,k)(b) as the minimum weight of a length-N word z with the last g coordinates of Δ^k z equal to b. This is exactly the cap-one inverse reserve. Let P be the least power of two at least g. Then

    R_(N,k)(b) = R_(P,P−g)(b)

pointwise in the original suffix b.

To prove one fold, write N=2m and k=m+j≥m. The last g coordinates lie in the second half. Since Δ^m=I+S^m, the second half of Δ^m z is the XOR w of its two halves. The second half of Δ^j Δ^m z can receive shifted contributions from the first half; those contributions are confined to its first j positions. Thus the **last g=m−j positions** are exactly the last g positions of the smaller Δ^j w, with the same prescribed b in the same order. For each w the minimum cost of two halves XORing to it is wt(w), attained with one half zero. Iterate until the remaining width P is less than twice g.

## Exact fixed-original-weight laws

If total original weight is W, each suffix b retains multiplicity binom(k,W−wt(b)), since the original discarded prefix is unconstrained. At P=g the reserve is simply wt(b), yielding a hypergeometric law. If P−g=d is a power of two, split the g specified syndrome positions into d modulo-d lanes. A lane with m specified bits has m+1 inverse positions. Start at zero, view the specified bits as jumps, and take the minority count of the resulting phase word. The two initial phases give the same minority count. Define L_m(x,y) by summing x^(number of jumps) y^(minority count) over the 2^m jump strings. Exactly as in Weil's composition formula this can be computed by counting alternating positive run lengths. The joint original-weight/reserve generating polynomial is

    (1+x)^k ∏_(syndrome lanes i) L_(m_i)(x,y).

The exponent is the *original* k, not the reduced order d. Thus a lane formula applies for every k=N−2^j+2^r with 0≤r<j, as well as for N−k itself dyadic. For N=32,k=20,W=16, the reduced problem is width 16, order 4, with 12 original suffix bits. Exact counts at reserves 0 through 8 are

    4,845; 434,112; 8,201,616; 51,338,912; 138,596,716;
    191,515,744; 144,368,080; 57,199,424; 9,420,941.

This is an exact combinatorial comparison under uniform original tapes at matched weight, not an arithmetic hypothesis on primes. The following replay checks 131,616 individual syndrome words up to width 16 against direct minimization:

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function syndrome(z,N,k){const mask=(1<<N)-1;for(let d=1;d<=k;d*=2)if(k&d)z=(z^(z<<d))&mask;return z>>k;}
function all(N,k){let arr=Array(1<<(N-k)).fill(Infinity);for(let z=0;z<(1<<N);z++){const i=syndrome(z,N,k);arr[i]=Math.min(arr[i],pc(z));}return arr;}
let tests=0;for(const N of [2,4,8,16])for(let k=0;k<N;k++){const g=N-k;let P=1;while(P<g)P*=2;const a=all(N,k),b=all(P,P-g);for(let j=0;j<a.length;j++){if(a[j]!==b[j])throw Error('bad');tests++;}}console.log(tests);
```
