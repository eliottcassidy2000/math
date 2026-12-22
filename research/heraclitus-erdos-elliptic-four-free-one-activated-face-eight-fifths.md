# Area-six elliptic activated faces: five-site exponent at least 8/5 at every height

2026-12-22. Combines [Hardy's primitive four-face AP](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md), Erdős's observation about height recurrence, and our [20/13 activated reciprocal fan](https://github.com/eliottcassidy2000/math/commit/6e1e5b0a5bc55379a5b15aec309605030196193b). It is a new FIVE-site geometry, not the extension by one fifth vertex of Hardy's original tetrahedron.

**Theorem.** The maximum normalized five-site critical Haar moment satisfies

    max A_5 >= X^(8/5-o(1))

for every sufficiently large X. Thus the exponent bracket is now [8/5,5/3]. Previous mixed construction gave 20/13; the five-site common trunk gives 3/2. This remains a CRT moment rather than a pointwise Erdős #367 estimate.

## Four free faces, one activated face

Take Hardy's primitive square AP a=A²,b=B²,c=C² with b-a=c-b=d=6D², and put e=a+3d. Let f=(a,b,c,e), P=abce. Choose g=e² and use the five literal sites

    0, gP/a, gP/b, gP/c, gP/e.

Their maximum is X_0=g b c e. The five face labels are d (omit zero), and a,b,c,e (omit the respective nonzero site). The three original AP factors and d are pairwise coprime. All pairwise gcds of the five labels divide 6: gcd(f_i,f_j) divides |i-j| since gcd(a,d)=1, and gcd(d,f_i)=1. So outside p<=5 each prime belongs to exactly one face. The differences of nonzero sites are
    gP * d(j-i)/(f_i f_j).
The differences with zero are gP/f_i.

For each p>5 dividing a,b,c or d, the four marked sites form a common residue ball of depth v_p(label)>=2, while the outsider is distinct already mod p. Their Haar contribution is at least p^v. For p|e, h=v_p(g)=2v and the inner four have depth 3v, the outsider exactly 2v. Their Haar contribution is at least p^(4v). Thus

    A_5 >= abcd e^4 exp(-O(log log D))

when the small-prime valuations of the five labels remain bounded. The normalized loss away from the marked primes is bounded below by the universal product, because expansion of nonnegative increments w_p-1 gives J_p>=1+5(M_p-1). The sum of log M_p over the marked primes is O(log log D) by the usual elementary split; no approximation to the actual CRT measure is needed.

On the bounded real arc in Hardy's area-six E, all a,b,c,d,e are comparable to R=D². Then X_0=Theta(R^5), A_5>=R^(8-o(1)). This solves the geometric part with one paid face, not five. The same construction with g equal only to the square of the exponent-one part of e outside p<=5 gives, if S=log of that part,
    log X_0=3 log R+2S+O(1),
    log A_5 >= 5 log R+3S-O(log log R).
Hence the exponent varies from 8/5 at S~log R to 5/3 when S=o(log R). The latter would attain the known upper exponent along a subsequence and asks for a single near-powerful LIFTED AP successor e, not five consecutive near-powerful integers. No such sequence is proved. For the uniform all-height theorem use fixed g=e², not the fluctuating simple-part variant.

## Every large height, without assuming the simple part is smooth

Use E:y²=x³-36x, P0=(12,36), nontorsion by Hardy's check. Consider the compact closure of the cyclic orbit in E(R)×E(Q2)×E(Q3)×E(Q5). Choose a small neighborhood of P0 in this product: real coordinates stay in the positive compact arc and all AP root rational functions, including the fourth square-value candidate r0²+18, avoid their zeros and poles at the three small primes. Every return to that fixed neighborhood has the needed bounded small-prime valuations. The visits of the cyclic orbit to an open set of its compact closure are syndetic: its integer translates form an open cover, which has a finite subcover. Hence positive returning indices n have bounded gaps. This does not assume simultaneous independent density at the places.

Write w=(x²+36)/y, the hypotenuse function. Hardy's three rational roots are the half-sum, w/2, and the half-difference, whose squares differ by 6. Negative valuations of their squares agree at every prime (adding an integer cannot cancel a negative valuation); accordingly all three reduced root denominators are equal, and the least common denominator D equals that of w/2. The poles of w/2 are exactly the identity and three nonzero 2-torsion points, all simple. Their sum is zero in the group, so the degree-four pole divisor is linearly equivalent to 4[O]. The standard canonical-height theorem therefore gives h(w(nP0)/2)=4 n² hhat(P0)+O(1) (h(x)=2 hhat). On our real compact arc, h(w/2)=log D+O(1). So
    log X_0(n)=10 log D+O(1)=40 n² hhat(P0)+O(1)
along the syndetic subsequence. The gaps between successive available log-heights are O(n)=O(sqrt(log X)), which are o(log X); choose the preceding certified height for any target X. Nondecreasing maximum then proves X^(8/5-o(1)) at every large height. This is only a leading-exponent transfer; it is NOT an O(sqrt(L)/log L) correction result. Hardy's rank-two height mesh is a possible next strengthening but is not needed here.

## Three distinct archives

- [THM-2323 same-gauge syndetic stalk](https://github.com/eliottcassidy2000/math/blob/17c95791d73446cc25ca5e8665708882327f0c27/01-canon/theorems/THM-2323-primitive-fixed-colour-cross-correlation-and-same-gauge-word-alignment.md): a common read at bounded gaps is stronger than an isolated successful hit. Here the compact product recurrence gives actual simultaneous archimedean and small-prime visits; no Fourier theorem is required.
- [Two-mark twin carry divisor-switch](https://github.com/eliottcassidy2000/math/blob/2ce0cfba29bd8250c4d47ce1f0771d36f4d177ea/research/hardy-littlewood-two-mark-upper-product-tail-divisor-switch.md): complementary product changes the charge from a tall modulus to its omitted factor. Here each site physically omits one face factor, yielding the exact four-way congruences and the height formula. This is not a twin-prime result.
- [Berggren inherited-rail denominator tariff](https://github.com/eliottcassidy2000/math/blob/c5dd624e0d77dd00a4a8cef3788c797c62aad1c3/research/berggren-inherited-outside-rail-prime-denominator-tariff_20261215.md): an invariant rational denominator pays for simultaneous local marks. Here the one least triangle-root denominator D pays for *four* already-powerful faces at once; the additional e phase is separately priced.

## Replay

Using Hardy's exact rational addition formulas, extended his 24 point fixtures to the five-site carrier, verified 720 named face-divisibility tests and every small-overlap check. The first point has a=1,b=25,c=49,d=24,e=73,D=2, max site 476545825. Finite tests do not prove the canonical-height statement, which is the standard height-machine result applied to the displayed rational function.

```js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
const lcm=(a,b)=>a/gcd(a,b)*b;
function R(n,d=1n){if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]), div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],r=n=>R(BigInt(n));
function plus(P,Q){if(!P)return Q;if(!Q)return P;let [x,y]=P,[z,w]=Q;if(eq(x,z)&&eq(y,neg(w)))return null;let m=eq(x,z)?div(sub(mul(r(3),sq(x)),r(36)),mul(r(2),y)):div(sub(w,y),sub(z,x));let u=sub(sub(sq(m),x),z);return [u,sub(mul(m,sub(x,u)),y)]}
let P0=[r(12),r(36)],Q=null,checks=0,rows=[];for(let n=1;n<=24;n++){Q=plus(Q,P0);let [x,y]=Q,U=div(sub(sq(x),r(36)),y),W=div(mul(r(12),x),y),H=div(add(sq(x),r(36)),y);U=[abs(U[0]),U[1]];W=[abs(W[0]),W[1]];H=[abs(H[0]),H[1]];let roots=[div(sub(U,W),r(2)),div(H,r(2)),div(add(U,W),r(2))],D=roots.reduce((a,b)=>lcm(a,b[1]),1n),[a,b,c]=roots.map(([n,d])=>(D*n/d)**2n),d=6n*D*D,e=a+3n*d;let f=[a,b,c,e],prod=f.reduce((x,y)=>x*y,1n),g=e*e,xs=[0n,...f.map(z=>g*prod/z)],X=xs[1];if(X!==g*b*c*e)throw Error("span");let marks=[d,...f];for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(j!==i)for(let k=j+1;k<5;k++)if(k!==i){let diff=abs(xs[j]-xs[k])/g;if(diff%marks[i]!==0n)throw Error("marked face");checks++;}for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(6n%gcd(marks[i],marks[j])!==0n)throw Error("small overlap");if(n<=3)rows.push({n,D:String(D),a:String(a),d:String(d),e:String(e),X:String(X)})}return {checks,rows}
```
