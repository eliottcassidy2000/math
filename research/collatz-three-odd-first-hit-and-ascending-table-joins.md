# A first three-odd boundary and exact ascending joins in the Collatz table graph

This combines the [old inverse ternary-address theorem](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/micro_macro_descent_atlas_20261205/COLLATZ-27-RECORD-BASIS-AND-OFF-DIAGONAL-POWERS.md), the [Zeckendorf–Ferrers distinction between a width and its carry](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md), and the [Gilbreath Young first-hit test](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/gilbreath-cap-two-first-hit-phase-transfer.md). The transferable move is to keep the first boundary contact and its exact remaining carry, not to identify Fibonacci widths with prime gaps or Collatz values.

## The first exit after repeated two-odd, one-even ascents

Use sign s=±1 and shortcut T_s(n)=(3n+s)/2 on odds, n/2 on evens. A packet is a maximal odd run (length a) and the subsequent maximal even run (length b), ending at an odd value. Retain the same starting address throughout. For a positive odd n>5 on either rail (or any positive odd n on the plus rail), put
```
v2(n+5s)=3j+r,    r∈{1,2,3},
u=(n+5s)/2^(3j+r).
```
There are exactly j initial packets of the shape (a,b)=(2,1). They strictly ascend. The first other packet starts at x=2^r 9^j u−5s, where:
```
r=1:  a=1 and b=v2(3^(2j+1)u−7s).
r=2:  a≥3; all earlier packets were strictly rising.
r=3:  a=2 and b=1+v2(3^(2j+2)u−5s)≥2.
```
Indeed the (2,1) condition is n+5s≡0 mod 16, and the return satisfies T_s^3(n)+5s=9(n+5s)/8. Each repetition uses three valuation levels until r∈{1,2,3}. At the exit, a=v2(x+s). Substituting x gives the exact even-run clocks. In the exceptional minus case n=5, the same (2,1) packet repeats as a tie, giving the unhalved pentagon; n=1 is the separate minus shortcut fixed point.

Consequently **2/7 of odd positive starts** on the plus rail reach their first run of at least three odd shortcuts without any earlier numerical descent below the start or any earlier strict coefficient crossing, just from the r=2 family. This is its exact density, not a claim that this family exhausts all failures. Each j contributes 1/(4·8^j) of odd starts, so requiring at least J preceding ascents in this family gives exact density 2/(7·8^J). The one-eighth here is the exact cost of another short ascent in this digit chart, not the fraction of retained table cells.

## Hitting the eligible wall versus actually descending

Here “eligible” means a strict crossing of the cumulative linear coefficient below one, the [coefficient-stopping-time distinction](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=9), not merely that a packet itself contracts.

On the plus rail, for r=1 or 3 use the exit's a above and let E=(3^a(x+1))/2^a−1 be the top even value. The first coefficient crossing before any run of three happens **in this exit packet** iff its exact even clock b reaches
```
t_coef = min {t≥1 : 2^(3j+a+t)>3^(2j+a)}.
```
If it does, the first actual drop in the packet instead needs b≥t_drop, where
```
t_drop = min {t≥1 : E<2^t n}.
```
These are distinct tests. The actual threshold is never earlier, because the additive map has positive offset; and for n≥5 it is at most one halving later: at t_coef the value is less than n+5, from E/2^t=(3^(2j+a)/2^(3j+a+t))(n+5)−(4·3^a+2^a)/2^(a+t). If the packet exits early, do not pretend that the unused next halving happened. To continue through further short packets, at each marked odd root use its actual even top E and compare the first active even step with E<2^t n for the **original** n. This is the Ferrers/Young first-hit test, one gate per row. The arithmetic bound does not show that an eligible gate always opens before a long run, or that every orbit drops.

## Exact first meetings of two long ascending packets

For given a,b and prospective positive odd return y, the packet backwards is unique on rail s:
```
x = 2^a (2^b y+s)/3^a − s,
valid iff 2^b y≡−s mod 3^a.
```
For an admissible positive start all a inputs before the first even one are odd, since the intermediate values plus s still have a positive dyadic exponent; the final even tail has exactly b steps since y is odd. In two arms with packet lengths (a,b) and (c,d), assume b≠d. The congruences on y are compatible **iff**
```
b ≡ d mod (2·3^(min(a,c)−1)).
```
This uses the exact order of 2 mod 3^h, from v3(4^k−1)=1+v3(k). The allowed y form one class mod 3^max(a,c), with infinitely many odd lifts. Choose y>3^max(a,c) and large enough for both starts to be positive. An odd pre-tail point at inverse odd depth i≥1 satisfies
```
z+s = 2^i(2^b y+s)/3^i.
```
Its 2-adic valuation is i. Thus a common pre-tail odd point across arms would force equal i and then b=d, impossible. No pre-tail odd point is y because any such equality would force y≤3^max(a,c), after clearing 3^i. Hence the first common shortcut vertex is exactly 2^min(b,d)y, with only the shared halving suffix afterwards. In the unhalved graph each odd shortcut inserts twice its target. The last odd step extends the even tail by one, and earlier inserted points are twice an odd pre-tail point. They cannot collide across arms or with the opposite tail (a tail entry of valuation one is 2y, already excluded). So the first common unhalved vertex is exactly **2^(1+min(b,d))y**.

Both packets strictly ascend in net height if 3^a>2^(a+b) and 3^c>2^(c+d), taking y sufficiently large. For any a≥2 take b=1, d=1+2·3^(a−1), and choose c arbitrarily large until the second inequality holds. Thus both odd runs can be arbitrarily long. An explicit positive-rail example uses (a,b)=(2,1),(c,d)=(12,7): starts 535131 and 593919 first meet at **2408092** in the unhalved graph (1204046 in the shortcut), then both arrive at the odd state 602023. These are genuine collisions along chosen branches, not proof that every starting address can join a descending branch.

## Physical table gluing is simultaneous, not merely pairwise

Label each outgoing **unhalved** edge from sign s and magnitude n by its single physical multiplication table of size m=4n+s. The two rails exhaust the odd sizes>1, and m=1 is the separate zero loop, with no arrow into it from a positive magnitude. The plus triangle 1→4→2→1 uses the physical sizes 5→17→9→5; its opposite-edge marks 4n−1 read **3→15→7→3**, so the three requested numbers are retained without assigning any physical size to two outgoing edges. The minus rail begins 1→2,2→1,3→8,4→2. The central pair is the archived wedge's pair n,3n+s.

Take any finite collection of these physical squares along either or both joining arms containing at least two adjacent labels, and put H=(m_min−1)/2. With centered coordinate and output alignment the exact maximal simultaneous common cells satisfy |a b|≤H, or 1≤a≤b and ab≤H in the one-eighth wedge. In fact a shared output r lies in [−H,H], and ab−r is divisible by the lcm of all square sizes. The two adjacent sizes are coprime even in the unhalved graph; their product is at least (2H+1)^2>H²+H≥|ab−r|. Thus ab=r exactly. Conversely every such unwrapped product agrees in all squares. The common core cannot by itself remember the meeting vertex; the marked output and its ternary join congruence do. If one includes the separate size-1 square in the drawing, the shared core reduces to its zero cell, still without a new dynamical transition.

## Replay

```js
const v2=n=>{let a=0;while(!(n&1n)){n>>=1n;a++;}return a;};
const T=(n,s)=>n&1n?(3n*n+s)/2n:n/2n;
const mod=(x,m)=>(x%m+m)%m;
const inv=(a,m)=>{let [b,x,y]=[m,1n,0n];while(b){const q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error('inverse');return mod(x,m);};
function packet(n,s){let a=0,b=0;while(n&1n){n=T(n,s);a++;}while(!(n&1n)){n=T(n,s);b++;}return [n,a,b];}
let count=0;for(const s of [1n,-1n])for(let n=7n;n<10007n;n+=2n){
 const h=v2(n+5n*s),j=Math.floor((h-1)/3),r=h-3*j;
 let x=n;
 for(let i=0;i<j;i++){const [y,a,b]=packet(x,s);if(a!==2||b!==1||y<=x)throw Error('ascent');x=y;}
 const [y,a,b]=packet(x,s);
 if((r===2&&a<3)||(r===1&&a!==1)||(r===3&&(a!==2||b<2)))throw Error('exit');
 const w=(n+5n*s)>>BigInt(h);
 if(r===1&&b!==v2(3n**BigInt(2*j+1)*w-7n*s))throw Error('b1');
 if(r===3&&b!==1+v2(3n**BigInt(2*j+2)*w-5n*s))throw Error('b3');
 count++;
}
function join(a,b,c,d,s){
 const P=3n**BigInt(c),k=2n**BigInt(d),y0=mod(-s*inv(k,P),P), y=y0+(y0%2n?2n:1n)*P;
 const path=(a,b)=>{const x=(1n<<BigInt(a))*(((1n<<BigInt(b))*y+s)/3n**BigInt(a))-s;
 let z=x,A=[z];for(let i=0;i<a+b;i++){z=T(z,s);A.push(z);}
 const [v,a0,b0]=packet(x,s);
 if(v!==y||a0!==a||b0!==b||y<=x)throw Error('join');
 return A;};
 const A=path(a,b),B=path(c,d),S=new Set(B);
 const expected=Array.from({length:Math.min(b,d)+1},(_,i)=>y<<BigInt(Math.min(b,d)-i));
 if(String(A.filter(x=>S.has(x)))!==String(expected))throw Error('intersection');
 const ord=A=>A.flatMap((v,i)=> i+1<A.length&&(v&1n)?[v,2n*A[i+1]]:[v]);
 const OA=ord(A),OB=new Set(ord(B)),OE=[2n*expected[0],...expected];
 if(String(OA.filter(x=>OB.has(x)))!==String(OE))throw Error('ordinary intersection');
 return [String(A[0]),String(B[0]),String(expected[0]),String(OE[0]),String(y)];
}
console.log({count,plus:join(2,1,12,7,1n),minus:join(2,1,12,7,-1n)});

```
