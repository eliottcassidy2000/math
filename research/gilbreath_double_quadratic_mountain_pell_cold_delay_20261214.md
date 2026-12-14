# Four equal ramps work; five equal ramps always fill a prime wheel

The [one-mountain construction](https://github.com/eliottcassidy2000/math/blob/02c902f3f94fd06c05511908d89b51217b389d9d/research/heraclitus_gilbreath_quadratic_mountain_cold_delay_near_unit_slope_20261214.md) gives a near-unit slope for every sufficiently large even cap. A second reversal can nearly double that slope again on an infinite sequence of caps. The [independent four-ramp proof](https://github.com/eliottcassidy2000/math/blob/45e94da926758490805b2a5dba6ec5c5f2cf5b/research/gilbreath_four_ramps_pell_hasse_cold_delay_20261214.md) finds the same Pell mechanism and identifies a prime obstruction for the fifth ramp. This note adds modest explicit four-ramp fixtures and eliminates even the prime exception: **the equal-ramp family cannot reach five**, whether or not a hot label is appended.

Let b≥5 and let C be the sequence of full gaps
```
2,4,...,2b,2b−2,...,4.
```
Take the word C,C,2,10. Its full gap cap is B=2b. Each of its first 4b−4 comparisons has full difference 2 and the next has full difference 8. Thus its cold delay is 2B−4 and first hot half-height is 4. There are 4b−1 labels. At b=599 and b=2036, the respective delays 2392 and 8140 occur in words admissible at every prime; the exact replay checks every prime up to the respective number of labels.

## Why the elliptic-curve estimate is needed

Write Q for the squares including zero in F_p and D=2(b²−1) for the translation after one copy of C. The full images containing all cold offsets are, for j=0,1,
```
a_j + Q,    a_j = jD−1/4;
c_j − Q,    c_j = jD+2b²+1/4.
```
Indeed the ascending offsets are jD+n(n+1) and the descending offsets are jD+2b²−n(n+1). The hot label has offset 2D+12. When two images of the same direction have a common root, merge them. When opposite images have a common root, they merge if −1 is a square but cover the whole field if −1 is not a square. Multiplying the cross-root differences by two leaves precisely
```
5,   4b²+1,   8b²−3.
```
So only p=5 or odd divisors of the last two numbers could present a problem. Since 4b²+1 is a sum of two squares with coprime coordinates, its odd prime divisors are 1 mod 4. If x²−8b²=−7, then 8b²−3=x²+4, again a sum of coprime squares (x is odd). The same conclusion holds more generally if 8b²−3 has no prime divisor 3 mod 4.

With the roots distinct after the allowed mergers, a common hole is a prescribed quadratic character sign at each of m≤4 distinct linear arguments. Sum the product of the m factors (1+s_j χ(t−r_j))/2. The constant term gives p/2^m; the linear sums vanish; each quadratic sum has magnitude one; each cubic and quartic sum has magnitude at most 2√p and 3√p by the [quadratic character-sum bound](https://web.math.princeton.edu/~nmk/mellin324book.pdf#page=6). At a root this product is at most 1/2, so excluding all roots subtracts at most m/2. Uniformly for m≤4, the common-hole count is at least
```
p/16 − (6+11√p)/16 − 2.
```
It exceeds one for p>257, and the one hot label cannot fill both holes.

Now take b≡1 modulo the product of odd primes at most 257. Then D=0 there and the four images reduce to the images of n(n+1) and 2−n(n+1), with just the extra label 12. Modulo 3 their union plus 12 misses 1. Modulo 5 it misses 3 and 4; modulo 7 it misses 1. At every p≥11 the one-mountain quadratic count gives at least two holes in the two images before the hot label. Prime 2 misses all odd classes. The Pell recurrence
```
(x,b) -> (3x+8b, x+3b)
```
preserves x²−8b²=−7, starts at (1,1), and is an invertible permutation on pairs modulo the product. Every multiple of its modular period returns to (1,1) there, giving infinitely many positive, unbounded b with the required congruences. These are existential large caps, not a near-double slope guaranteed at every cap.

## Why even the fifth ascent is impossible

Start the third copy and stop as soon as it reaches the peak (five ramps). The descending root of the first mountain and ascending root of the third have doubled difference 9−4b². For odd b, 2b−3≡3 mod 4 has a prime divisor p≡3 mod 4 with p≤2b−3. At this p the two roots coincide with opposite orientations. Both are actual full images: n=0,…,b−1 includes a representative of each pair {n,−1−n} since p≤2b−1. The residue wheel is filled. For even b the same argument works with a proper prime divisor 3 mod 4 of 2b+3, when 2b+3 is composite, since p≤(2b+3)/3≤2b−1.

It remains to consider even b with p=2b+3 prime. Write r=19/4 in F_p for the common root and note b=−3/2, D=5/2 in that field. At this prime the third ascent uses n=0,…,b, so it covers r plus all nonzero squares but misses r itself. The first descent uses n=0,…,b−1, so it covers r minus all squares except 0 and 1. These claims follow by pairing n with p−1−n: a complete interval of representatives is 0,…,b+1; the last two indices b and b+1 give (n+1/2)²=1 and 0. As p≡3 mod 4, only r and r−1 can be uncovered by the two ramps. But r−1=15/4 is the offset (b−1)b in the *first* ascent, so only r remains.

The first ascent also covers r if 5 is a nonzero square, because r−a_0=5 and the first ascent misses only its own zero-square center. Therefore a hole requires χ_p(5)=−1. By quadratic reciprocity p≡2 or 3 mod 5, so b≡2 or 0 mod 5. At either of those phases the five completed ramps fill F_5: use Q'={0,1,2}, the image of n(n+1) mod 5, and the three translates jD+Q' (j=0,1,2). For b≡2, D≡1, so these three ascents already fill F_5; for b≡0, D≡3, so their union also fills F_5. All three ascents contain a complete set of mod-5 arguments for b≥5. This removes the remaining prime case. No hot-append choice can help. At b=599, for example, p=239 already kills the fifth ramp; a nearly identical construction would need genuinely different peak geometry.

All these are statements about admissible masks, not occurrence as a block of consecutive primes. They rule out any universal linear-in-cap cold-delay bound with slope below two based on wheel admissibility alone.

## Exact fixture replay (JavaScript)

```js
const assert=(x)=>{if(!x)throw Error("certificate failed");};
function gaps(b,copies){
 const C=[...Array.from({length:b},(_,i)=>2*(i+1)),
          ...Array.from({length:b-2},(_,i)=>2*(b-i-1))];
 return [...Array.from({length:copies},()=>C).flat(),2,10];
}
function offsets(g){
 const A=[0];for(const d of g)A.push(A.at(-1)+d);return A;
}
function primes(N){
 const P=[];for(let p=2;p<=N;p++)if(P.every(q=>q*q>p||p%q!==0))P.push(p);
 return P;
}
for(const [b,labels,span] of [[599,2395,1435212],[2036,8143,16581192]]){
 const G=gaps(b,2), A=offsets(G);
 assert(G.every(x=>x<=2*b)&&G.includes(2*b)&&A.length===labels&&A.at(-1)===span);
 assert(G.slice(1,-1).length===4*b-4&&G.slice(1,-1).every((x,i)=>Math.abs(x-G[i])===2));
 assert(G.at(-1)-G.at(-2)===8);
 for(const p of primes(A.length))assert(new Set(A.map(x=>x%p)).size<p);
}
assert(new Set(offsets(gaps(599,3)).map(x=>x%239)).size===239);
for(let b=5;b<=300;b++){
 const C=gaps(b,1).slice(0,-2), asc=Array.from({length:b},(_,i)=>2*(i+1));
 const A=offsets([...C,...C,...asc]);
 const W=2*b+(b%2?-3:3), Q=primes(W).filter(p=>W%p===0&&p%4===3);
 assert([5,...Q].some(p=>new Set(A.map(x=>x%p)).size===p));
}
for(const p of primes(257).filter(p=>p>2)){
 const s=new Set([12%p]);
 for(let n=0;n<p;n++){
   const q=n*(n+1)%p;s.add(q);s.add((2-q+p)%p);
 }
 assert(s.size<p);
}
console.log("Two exact fixtures, small-prime Pell phases, and the five-ramp obstruction verified");
```
