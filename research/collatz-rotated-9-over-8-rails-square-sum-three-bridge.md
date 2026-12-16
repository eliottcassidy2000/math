# Rotated 9/8 rails give neighboring-seed joins and an exact square-sum bridge

This strengthens the [centered fast-pair splices](https://github.com/eliottcassidy2000/math/blob/69f50b889dbedd3f238c64a27da93278040faa87/research/collatz-long-first-meetings-after-fast-pair-ascent.md) by replacing the half-scale mate with the **nearby** mate n−2. It also gives an actual square-sum subfamily. It does not identify either graph with the other.

## The centers −1, +5, and −7 are three actual fixed-point calculations

Write a bit for input parity in the signed shortcut T_ε. The one-bit odd packet on the plus rail fixes −1. The 110 packet on the minus rail is (9x−5)/8 and fixes +5. On the plus rail, rotate 110 to 101: it has affine map (9x+7)/8 and fixes −7, the next phase in the negative 3-cycle. The original plus 110 fixes −5. In the respective centered coordinates both rotated packets multiply by 9/8:

    P(x)=(9x+5)/8,       Q(z)=(9z+7)/8,
    Q(x−2)=P(x)−2.

These are formal identities; the dyadic guards below make the corresponding iterates legal. Under the raw signed multiplication-table address 4x+1 the two packet-boundary tables on these plus arms are exactly 8 apart, hence coprime. They have just the ordinary Ferrers overlap by the [exact table law](https://github.com/eliottcassidy2000/math/blob/d902da1e06afb9dd35bc995545dce4525fb8925d/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md), not the prior mod-19 wrapped overlap of half-scale arms.

## A fresh join with different first drops

Fix k≥1 and choose u≥1024 with 9^k u≡17 mod 64. In particular u≡1 mod 8, the two-even spill class in the question. Put n=8^k u−5 and m=n−2=8^k u−7. The paths follow respectively

    P^k then F=001100,       Q^k then G=010001.

Both repeated-packet prefixes are legal because their common offset is divisible by 8^k. They land at x=9^k u−5 and x−2. The primary exit starts with exactly two even shortcuts, as the guard says. The two formal tails are

    F(x)=(9x+20)/64,         G(z)=(9z+38)/64,
    G(x−2)=F(x)=(9·9^k u−25)/64.

Terminal integrality (the congruence above) verifies every intermediate parity on both tails, since all suffix multipliers of the prefix numerators are odd. Their last incoming edges differ: the primary half-step and the mate's odd step. They are therefore fresh in the sense of the signed table discussion.

These paths first meet exactly at the two displayed endpoints. To prove it, express each height as its affine coefficient times u plus its shadow at the negative center. All coefficient denominators divide 64, and the shadows lie between −10 and 0, so u≥1024 prevents any equality if the coefficients differ. Along the packet rails the only shared shadows are −5,−7,−10. At a given shadow their phase slope ratios have odd 3-adic valuation (4/3 or 3/2), so no integer power of 9/8 makes them equal. The lists of exit shadows after the entry are

    F: −5/2, −5/4, −11/8, −25/16, −25/32, −25/64;
    G: −7/2, −19/4, −19/8, −19/16, −19/32, −25/64.

Their sole shared term is final, and none is one of the rail shadows. For example, even the small pair 59 and 57 (k=2,u=1, checked directly) first meet at 11 after twelve shortcuts, although the uniform first-meeting proof above uses the simple large-u guard.

For k≥17, the minimum primary tail slope 9/64 still puts every primary value strictly above n, because (9/8)^k·9/64>1 and the same coefficient-grid argument dominates the bounded shadow. The all-110 primary prefix also stays above its seed. But the mate first drops exactly at shortcut **two**, after the initial 10 of its first 101. Neither path sees 111 before meeting. Thus an arbitrarily long delayed primary leg can first meet a neighbor that already crossed its own boundary at the second step. That difference is visible only with separate source marks.

## An infinite coincidence with a length-three square-sum geodesic

The [8 and 9 square-sum archive](https://github.com/eliottcassidy2000/math/blob/2450c9a4ba91feb07265a15f709cacc68d77121d/research/square_sum_8_9_rule90_endpoint_observability_and_chord_20261214.md) marks distinct physical ports, not interchangeability of adjacent integers. The useful operation here is the older [square-sum reflection composition](https://github.com/eliottcassidy2000/math/blob/e34a31e05585719a17565c1ab8acc35c44db7054/01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md): do not replace a sequence of reflected contacts by its endpoint label.

For each fixed k≥2 this same Collatz family contains infinitely many pairs n,m whose graph distance in the square-sum graph on [1,n] is **exactly three**. Take any admissible n₀ in the above residue class, so n must agree mod 2^(3k+6). Set H=2^(3k+5). Choose B≡4, C≡2 mod H, and choose A with

    A² ≡ (n₀−1)/2 +12  (mod H).

The right side is 1 mod 8 because n₀≡−5 mod 64; it therefore has an odd square root modulo H (lift one precision bit at a time). By adding multiples of H, put B<C<A close enough together that A²<B²+C². For instance B=10H+4, C=11H+2 and A=12H+a with 0≤a<H works, and adding an arbitrary common multiple of H makes them arbitrarily large. Define

    n=1+2(A²+C²−B²),   m=n−2,
    x=(2A)²−n,          y=(2B)²−x.

Then n is in the required Collatz class; the choice of ordered nearby squares gives 0<x,y<m with x≠y, and

    n — x — y — m,     edge sums (2A)², (2B)², (2C)².

There cannot be a shorter path. For k≥2, n+m≡20 mod 32 is not a square. A common neighbor of n,m would make two squares differ by two, impossible mod 4. This is a literal shared family, not a claim that the Collatz meeting is a square-sum edge or that arbitrary graphs admit such an embedding.

## Replay

```js

const assert=x=>{if(!x)throw Error("certificate")};
function play(n,w){
 const a=[n];for(const p of w){assert((n&1n)===BigInt(p));n=p==="1"?(3n*n+1n)/2n:n/2n;a.push(n);}return a;
}
function check(n,k){
 const m=n-2n,A=play(n,"110".repeat(k)+"001100"),B=play(m,"101".repeat(k)+"010001"),v=A.at(-1);
 assert(v===B.at(-1)&&!A.slice(0,-1).some(x=>B.includes(x))&&!B.slice(0,-1).includes(v));
 assert(B.findIndex(x=>x<m)===2);
 if(k>=17)assert(A.every(x=>x>=n));
 return v;
}
function root(a,j){
 let r=1n;assert((a-1n)%8n===0n);
 for(let k=3n;k<j;k++)if((r*r-a)%(1n<<(k+1n)))r+=1n<<(k-1n);
 assert((r*r-a)%(1n<<j)===0n);return r;
}
let examples=[];
for(let k=2;k<=32;k++){
 const K=BigInt(k),f=8n**K,g=9n**K,H=1n<<(3n*K+5n);
 let u=1n;while((g*u-17n)%64n)u++;
 const n0=f*u-5n, A=root((n0-1n)/2n+12n,3n*K+5n)+12n*H, B=4n+10n*H,C=2n+11n*H;
 const n=1n+2n*(A*A+C*C-B*B),m=n-2n;
 assert((n-n0)%(2n*H)===0n);
 const x=4n*A*A-n,y=4n*B*B-x;
 assert(0n<x&&x<m&&0n<y&&y<m&&x!==y);
 assert(n+x===(2n*A)**2n&&x+y===(2n*B)**2n&&y+m===(2n*C)**2n);
 assert((n+m)%32n===20n);
 const v=check(n,k);
 if(k===2||k===17||k===32)examples.push([k,n,m,x,y,v].map(String));
}
const A=play(59n,"110110001100"),B=play(57n,"101101010001");
assert(A.at(-1)===11n&&B.at(-1)===11n&&!A.slice(0,-1).some(x=>B.includes(x)));
console.log({examples});
```
