# An absorbing Pascal state and a sharp two-prime-gap wheel

**Scope.** Unconditional deterministic bounds on maximal-height cones and on two-valued initial blocks of actual prime gaps. One depth-one corollary under a local cap. This neither establishes a global shallow-block bound nor proves Gilbreath.

Read the [middle-seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-lucas-middle-seam-threshold-rank.md), the [Rule 90 decimation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-two-cell-inverse-and-decimation-staircase.md), the [marked-simplex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-simplex-rows-ternary-budget-and-fifteen-clock.md), and [Chase–Hunter–Tao §5](https://arxiv.org/html/2607.08712v1#S5). The [July two-axis archive](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) supplies the figurate split. [Cauchy's current boundary note](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md) deals with fixed versus unannounced binary deadlines. The wheel below uses actual gap sizes, not an arbitrary scaled binary pattern.

## The four-zero tile and the operation to retain

Let T_n=n(n+1)/2. On the integer cell (i,j), the diagonal labels i+j+1 and (i−j)/2 give
`T_i−T_j=(i+j+1)(i−j)/2`. At (−1,−1),(0,−1),(−1,0),(0,0), the ordered coordinate pairs are respectively (−1,0),(0,1/2),(0,−1/2),(1,0). Rows j=−1,0 are T_i; columns i=−1,0 are −T_j. On j=0 the two doubled integer factors are consecutive m=i+1 and n=i. For i≥1 their Gaussian square gives the primitive triple (2i+1,4T_i,4T_i+1). More generally the coordinate pair, rather than its product, retains the ratio m/n and hence the conic parametrization.

The July figurate archive distinguishes coning (one more prefix sum takes binom(n+k−1,k) to binom(n+k,k+1)) from adding one polygon side (add T_(n−1) to the n-th polygonal number). These are not interchangeable operations. A signed unit step is the discrete derivative of T; prefix summation is the inverse of the signed derivative once a boundary is named. For absolute differences, curried evaluation with a known neighbor c is F_c(x)=|x−c|. The two real comparison branches are affine Möbius maps x−c and c−x extending to the Riemann sphere separately. They do not glue to a single meromorphic map on the sphere: the identity theorem would force the same affine map on both real intervals. The branch can be discarded for the highest-level predicate only after changing the information kept, as follows.

## Exact masked Pascal machine at the maximum

Write D for adjacent absolute difference and assume a finite top word is in [0,H] for integer H≥2. Its apex is H iff every leaf lies in {0,H} and the number of H's in odd Pascal positions is odd. Here the position j is odd in Pascal row n−1 when j is a bit-submask of n−1 (Lucas), including both endpoints.

Proof of necessity: if the apex is H, one child is H and the other zero. By induction the whole top word of the H-child is binary {0,H}. The sibling cone shares all but the one outside endpoint with it. In a cone all of whose top sites except one endpoint are multiples of H, the apex's distance to Hℤ is exactly the endpoint's distance to Hℤ. Follow the boundary from that endpoint: at every step the neighboring subcone consists wholly of multiples of H, and replacing x by |x−mH| preserves the distance. The zero sibling thus forces the last endpoint to be a multiple of H. Sufficiency and the Pascal formula now follow from XOR on the binary cone. For depth ≥1 one can subtract the same lower bound L from all leaves and replace H by the range benchmark H−L.

An exact three-state local machine keeps 0,1 for a clean cone with binary output 0,H, and an absorbing state * for a cone containing any non-extreme leaf. Combine clean states by XOR and any other pair into *. It recognizes whether the apex equals H but does not promise to distinguish the actual smaller value inside *. Three states are necessary for a homogeneous exact machine whose output is the H predicate: H differs immediately from a lower value, and 0 differs from a strict interior value after one comparison with H. At announced width, stream the corresponding test with a Lucas parity accumulator and one dirty flag. In the clean binary region, a planted amplitude H defect in a constant row gives H times a Pascal mod-2 cone after the first difference. For example the half-gaps in the picture start with a twin pair, which produces a zero, but the prime arithmetic must still prohibit tall surviving cones. A different CA can be compared with the same Pascal operator without identifying them: Rule 30 in coordinates L,C,R is L xor R xor (C and not R). Its extra term is an injected, state-dependent gate, absent from the clean binary Gilbreath machine. No universality claim is needed.

## Exact two-modulus wheel on two actual gap sizes

Let a,b be distinct positive even gaps. A block of successive prime gaps using only a,b traces a walk with those steps, starting at an integer and never hitting 0 modulo any wheel prime smaller than every prime in the block. In particular:
* If a and b have equal nonzero residues mod 3, the block has at most one gap.
* If they have opposite nonzero residues mod 3, the steps must alternate. Choose the least odd prime q≥5 not dividing s=a+b. Put k≡−a/s (mod q), 0≤k<q, t=2k+1. The exact maximum **number of gaps in the wheel** mod 3q is L=max(t,2q−t)−2.
* If exactly one gap is divisible by 3, call it b. The a step can occur at most once: it switches between the two nonzero mod-3 states and then is blocked. Choose the least prime q≥5 not dividing b and let t≡a/b (mod q), 0≤t<q. The exact maximum in this wheel is L=q−1 if t=0, q−2 if t=1, and 2q−1−t if t≥2.
* If both gaps are multiples of 3 this wheel argument is silent. It is not valid to infer a bound in this case just from the same two-state mod-3 proof.

Assume the primes in the original gap block are >q (use q=3 in the first case). Every listed wheel maximum is therefore an unconditional upper bound for that prime block. It need not be attained by consecutive primes.

Proof in the alternating case: extend an alternating walk indefinitely in both directions modulo q. The even-indexed sites run in addition steps s, as do the odd-indexed sites, and s is a unit. Over period 2q there are two forbidden sites. After rotating so an even forbidden site is at index zero, the odd forbidden site is at t because ks+a=0 mod q. Reversing the phase swaps the spacings. The longest run between forbidden sites contains max(t,2q−t)−1 vertices, one fewer gaps. CRT independently picks the mod-3 start allowing the phase. In the loiter case a run with no switch has at most q−2 gaps b. For one switch let y be the residue immediately before it in units of b, with y and z=(y+t) mod q both in [1,q−1]. There can be y−1 earlier b's and q−z−1 later b's, for q−1+y−z total including the switch. If t=0 this is q−1. For t=1 legal wrap is impossible, giving q−2. If t≥2 wrap with z nonzero occurs and gives the stated maximum. CRT picks the mod-3 allowed start. Each maximal wheel word is feasible by construction.

Apply this to normalized gaps g=(p_next−p)/2−1 in {0,d}, with a=2 and b=2(d+1). The degenerate all-zero block has length at most one above 3. For d≥1 the first three cases exhaust the possibilities. Thus every depth-zero two-valued block from the Chase–Hunter–Tao obstruction list has O(log(2+d)) gaps once its primes exceed the displayed q. Indeed the product of primes from 5 through just below q divides either 2(d+2) or 2(d+1), and the elementary Chebyshev product bound (or PNT) makes q=O(log(2+d)). Examples: d=2,3,4,5,29,104 have wheel maxima 7,1,7,3,9,19. This is a uniform asymptotic bound after the stated prime-size cutoff, not a prime-tuple conjecture.

**Combining the operations.** Suppose a window of actual normalized prime gaps is capped by H. If a subcone has at least L(H)+1 leaves and all its associated primes exceed q(H), it cannot have apex H: the exact maximum predicate would force a forbidden {0,H} run. A longer prime-gap window under the same cap therefore drops to cap H−1 after L(H) differences, wherever the full subcone fits. This does not iterate automatically because later rows are not gaps.

**First shallow lift.** If a block in Dg has letters in {0,d}, the supporting g-block lies in one residue class r modulo d. Under 0≤g≤H<2d there are at most two possible letters. If exactly two are available and the corresponding actual gaps are not both divisible by 3, the same explicit wheel bound applies to the supporting block. It also applies with r≠0: the marked residue is part of the chart, not an assumed twin-gap anchor. If only one gap a is available, the least prime not dividing a bounds the constant run by q−2 above q. Both gaps divisible by 3, higher depth, and dropping several levels without new arithmetic remain separate.

**Order of the remaining difficulty.** No bound independent of d follows solely from admissibility. Take b the primorial of all primes less than the next prime q, d=b/2−1, and the pattern {0,b,…,(q−2)b}. It uses q−2 copies of d, is one residue mod every prime less than q, and has fewer than q entries at all others. Thus it is admissible and q has order log b along the primorial family. Conditional on Dickson's conjecture one can make these primes consecutive as well. Force each unwanted intervening offset to be composite modulo its own distinct prime larger than the full span, choose the initial residue by CRT, and apply Dickson to the desired forms on that progression. The imposed primes miss every desired offset; for all other primes admissibility is unchanged by the invertible affine change of starting point. This is a lower bound for what an all-prime congruence screen could prove, not an unconditional prime lower bound.

## Replay
JavaScript (run with node). Scans checked 219,324 bounded words and 3,401 two-gap choices.
```js
const A=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0];};
let mc=0;for(let H=2;H<=6;H++)for(let n=1;n<=6;n++)for(let k=0;k<(H+1)**n;k++){let x=Array.from({length:n},(_,i)=>Math.floor(k/(H+1)**i)%(H+1));let p=0;for(let i=0;i<n;i++)if((i&(n-1))===i&&x[i]===H)p^=1; if((A(x)===H)!==(!!p&&x.every(z=>z===0||z===H)))throw Error(JSON.stringify({H,n,x}));mc++}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const isprime=q=>q>1&&Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(p=>q%p);
function wheel(a,b) {
 if(a%3&&b%3&&a%3===b%3)return {q:3,L:1,k:"both equal"};
 if(!(a%3)&&!(b%3))return null;
 let alt=!!(a%3&&b%3); if(!alt&&a%3===0)[a,b]=[b,a];let q=5;while(!isprime(q)||(alt?a+b:b)%q===0)q++;
 if(alt){let k=0;while((k*(a+b)+a)%q)k++;let t=2*k+1;return {q,L:Math.max(t,2*q-t)-2,k:"alternating"};}
 let t=0;while((t*b-a)%q)t++;return {q,L:t===0?q-1:t===1?q-2:2*q-1-t,k:"loiter"};
}
function walk(a,b,q){let m=3*q;let states=new Set(Array.from({length:m},(_,i)=>i).filter(x=>x%3&&x%q));let A=states;
for(let k=0;k<2*q+3;k++){A=new Set([...A].flatMap(i=>[a,b].map(d=>(i+d)%m)).filter(j=>states.has(j)));if(!A.size)return k;}
return Infinity;}
let wc=0; for(let a=2;a<=140;a+=2)for(let b=a+2;b<=180;b+=2){let w=wheel(a,b);if(!w)continue;let actual=walk(a,b,w.q);if(actual!==w.L)throw Error(JSON.stringify({a,b,...w,actual}));wc++;}
console.log({mc,wc,table:[2,3,4,5,6,7,10,14,29,32,104].map(h=>[h,wheel(2,2*h+2)])});
```
