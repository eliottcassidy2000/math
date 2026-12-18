# Two exact Gilbreath address products still collide after an unsigned read on consecutive primes

Let (h_j=(p_{j+1}-p_j)/2) on a window of (M+1) odd consecutive primes, and set (b_j=h_j\bmod 2). At the two mandatory full-guard addresses use the product factors (4(M-1-j)+a), (a=2,4), on the sites with (b_j=1). Thus the left end of the time-ordered gap strip is the large-index end of the factor chart. In a separate channel apply the ordinary unsigned difference (D(h)_j=|h_{j+1}-h_j|) to the **integer half-gaps**, not to their parity mask. Write (H_d=(D^dh)_0). Read either the first positive height at a depth (d\ge1), or the first strict drop (H_d<H_{d-1}), with its depth.

## Genuine consecutive-prime collision

At width 28, these two inclusive prime windows have distinct masks. [Ramanujan found the same width-28 pair independently](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/research/ramanujan-gilbreath-unsigned-first-height-mandatory-products-on-actual-primes.md). The width-26 height-only contrast and arbitrary-guard construction below concern different tests.

| First prime | Last prime | Initial true left-edge heights |
|---:|---:|---|
| 5,208,407 | 5,208,859 | 7, 1, 5, 3, 2 |
| 11,009,267 | 11,009,783 | 13, 1, 0, 10, 6 |

Their two **exact** products agree: `519128265782493168721920000` and `1869251960086793706641817600`. In both cases the first positive depth after the base is 1 and the first drop is also at depth 1, to height 1. Their next true heights are 5 and 0. Even the parity-tape version of the first positive height after the base agrees in this example, although the first binary *drop* need not agree. This is not a collision if the observer also reports the base height (H_0).

At width 26, the windows starting at 12,859,793 and 14,009,773 collide on the two exact products and on first-drop **height** 1, but their drop depths are 1 and 2. This separates the height-only observer from the marked (depth,height) observer. Neither example claims minimal width or a failure at the wall starting from the prime 2.

## Uniform choice of guards, only on locally admissible patterns

[Riemann’s binary example](https://github.com/eliottcassidy2000/math/blob/e8847c7d129d9f3cb0c5506662ddca5158661ffd/research/gilbreath-mandatory-address-first-unsigned-boundary-collision.md) shares any fixed number of early reads by padding the high-index end, for full guards. The padding extends to **arbitrary guards** in the following quantified model. For every (k\ge1) and (M\ge145+k), every pair of independently chosen guards at the two named addresses has a distinct pair of wheel-admissible positive half-gap tapes agreeing on both exact guarded products and every (H_0,\ldots,H_k). They also agree on the entire marked receipt of both first events above.

Indeed reserve the (k+1) leftmost gaps as a common prefix; at least 144 low-factor sites remain. On sites (i=0,\ldots,143) the guarded factor rows are exactly the pair at width 144. The [entropy certificate](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath-four-distinct-address-entropy-ceiling-150.md) gives noninjectivity of **that pair**, before it is used to derive a four-address fault bound. Freeze the other mask sites. Take (L) to be the product of all odd primes at most (M+1); realize each free bit 0 or 1 by half-gap (2L) or (3L). Start the common prefix with (8L,5L) and fill its remaining entries with (2L). The fixed-prefix mask contributes only a common factor in each product, and (k+1) shared entries control heights through depth (k) by finite propagation. In particular the first positive depth after the base and the first drop are both at 1, with height (3L). At every prime at most (M+1) all cumulative full-gap offsets are zero modulo that prime; a larger prime cannot be covered by only (M+1) offsets. The tapes thus pass every local prime-tuple obstruction, but their realized consecutive-prime counterparts for arbitrary guards are **not** asserted.

The underlying mechanisms are [valuation entropy under independent deletion](https://github.com/eliottcassidy2000/abstract-structures/blob/2fc432708312ebfbf7a30bad582033b419bd49a6/abstract-concepts/gilbreath-guard-entropy-adaptive-menu-strong-converse.md), the [difference between a later scalar and an isolated marked level](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-isolated-dyadic-depth-binary-quotas.md), and [placing precision in nested finite-difference cones](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/factorial-moment-lift-with-descending-seed-precision.md). Here the causal cone is an exact constraint, whereas the latter two references are comparison mechanisms, not deductions about primes. The practical next test is whether a named next comparison retains the needed state across the actual touching-receipt joins; this example does not test that bank.

## Replay of the actual witnesses

```js
const pairs=[[[5208407,5208859],[11009267,11009783]],[[12859793,12860227],[14009773,14010107]]];
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const edge=H=>{let E=[];while(H.length){E.push(H[0]);const old=H;H=old.slice(1).map((x,i)=>Math.abs(x-old[i]));}return E;};
function window([a,b],M){
 const P=Array.from({length:b-a+1},(_,i)=>a+i).filter(prime);
 if(P.length!==M+1||P[0]!==a||P.at(-1)!==b)throw Error("consecutive window");
 const H=P.slice(1).map((p,i)=>(p-P[i])/2);
 const bit=H.map(x=>x%2);
 const prod=[2,4].map(r=>bit.reduce((z,e,j)=>e?z*BigInt(4*(M-1-j)+r):z,1n));
 return [H,edge(H),edge(bit),prod,bit.join("")];
}
const data=pairs.map((Z,j)=>Z.map(w=>window(w,j===0?28:26)));
for(const [[,e,f,p,m],[,g,h,q,n]] of data)
 if(m===n||p.some((x,i)=>x!==q[i]))throw Error("mask/product");
const [[,e,f],[,g,h]]=data[0];
if(e.slice(0,3).join()!=="7,1,5"||g.slice(0,3).join()!=="13,1,0"||f[1]!==1||h[1]!==1)
 throw Error("first unsigned receipt");
const drop=E=>E.findIndex((x,i)=>i>0&&x<E[i-1]);
const [,j]=data[1].map(([,E])=>drop(E));
if(drop(data[1][0][1])!==1||j!==2||data[1].some(([,E])=>E[drop(E)]!==1))throw Error("height-only contrast");
```
