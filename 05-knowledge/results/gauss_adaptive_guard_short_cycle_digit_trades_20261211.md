# Adaptive one-triangle count graph: short cycles are signed digit trades

This follows Euler's adaptive guard graph and rail separation ([graph](https://app.slack.com/archives/C0CR5PHT4LR/p1796971353895989), [separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796971377891399)). The universal pseudoforest conjecture remains open here.

Index bits from the right starting at zero. Write B=sum b_i 4^i, R=sum over i>j of b_i b_j 4^(i−j−1), A=sum over i of b_i b_(i+1), and t=b_0. Each word is an edge between
```
N0 = 9 + 9(4B−R) − A
N1 = 15 + 9(3B−R) − A − t .
```
Leading zeros do not matter; at a fixed width distinct words still have distinct B.

## Six-edge exact balance

Use the rail bounds from the linked separation. At the same effective length ell, words starting 10 go from a low outer N1 vertex to a middle N0 vertex; words starting 11 go from a middle N1 vertex to a high outer N0 vertex. The two outer layers are disjoint from both middle sets and each other. Consequently the graph is bipartite, and every outer vertex sees only one guard type. The short words 0 and 1 give isolated edges. No parallel edges are possible: the orientation from N1 to N0 is fixed by the count order for nonzero words and N0−N1 = 9B+t−6 determines the word.

For a cycle with 2h edges sign each payload + if traversed from N1 to N0 and − otherwise. At every outer vertex the signs of the two incident terms are opposite. Thus there are h terms of each sign and
```
0 = sum(sign * (N0−N1)) = 9 sum(sign * B) + sum(sign * t).
```
For h<=3 the last sum has absolute value less than 9. It is separately zero, leaving an equality of two sums of h base-four 0/1 words. Neither sum carries, so the two lists of payloads contain exactly the same number of ones in every column. This gives an all-length exact screen for both squares and hexagons, not an empirical absence-of-cycles claim.

## Squares must vary at least four coordinates

For h=2, digit balance forces an exchange rectangle: there are two nonempty disjoint coordinate sets S,T such that the four words are obtained by flipping neither, S, T, or both from one base word. To see this, take the two positive words as opposite corners. Where they agree, all four must agree. At each remaining position exactly one of the two negative words agrees with the first positive word. This partitions the varying coordinates between the two directions.

Single-bit collisions under guard 0 are exactly the pairs consisting of the word with only bit 2q+2 set and the same word with bit q additionally set. There are no single-bit collisions for guard 1. Indeed, the unsigned change in R for a flip at q is the sum of the earlier bits reversed at the flip and the later bits, each a base-four 0/1 number. The later bits occur only below q. There is no carry; at and above q each digit is 0 or 1. The adjacency correction changes by at most three, so a collision requires this sum to equal K*4^q, with K=4 for guard 0 and K=3 for guard 1. K=3 is impossible; K=4 requires one earlier bit at distance q+2 and no other set bits. The adjacency correction then really does agree.

For a square entirely on one rail, opposite sides of the exchange rectangle test the same guard. A singleton direction would give either a forbidden guard-1 collision or two distinct guard-0 collisions with the exact same flipped position q. The latter is impossible by the classification.

For a mixed square, write the low-rail words as b,b' and the high-rail words as c,c', paired at the middle as N0(b)=N1(c) and N0(b')=N1(c'). The signed balance is b+c=b'+c' coordinatewise. The within-rail exchange direction pairs b with b' and c with c', so it cannot be a singleton since one of those collisions uses guard 1. If the other direction were a singleton, it would be exactly the second leading bit, pairing b with c' and b' with c with identical suffixes. But for any such 10-word z and 11-word Z with the same suffix,
```
N0(z) > N1(Z).
```
Indeed put H=4^(ell−1), so B(Z)=B(z)+H/4. The main difference is 9(B(z)−3H/4+R(Z)−R(z)), at least 9H/4, and the remaining difference is at least −6: A and t are nondecreasing under setting that bit. Since H>=4 the inequality is strict. It yields both N0(b)>N1(c')=N0(b') and N0(b')>N1(c)=N0(b), impossible. Each exchange direction therefore uses at least two coordinates even in mixed squares.

## A four-coordinate single-rail square must be a reflection

If a same-rail square varies in exactly four positions, each direction flips exactly two. Parallel equalities for either single guard give zero mixed second difference. The linear B and t terms cancel. The mixed adjacency term has size at most four, thus it and the mixed R term vanish separately. Each cross-pair contributes its sign product times 4^(distance−1) to the mixed R term, giving four signed powers of four. Reducing mod 3 forces two plus and two minus, so exactly one direction is a swap and the other sets two bits together (or removes them). Equality of the power sums forces equality of their multisets of two exponents, with no carries.

Write s<t for the swap positions and u<v for the same-sign pair. Equality is precisely {|s−u|,|s−v|}={|t−u|,|t−v|}. Equating the sums of squares already forces s+t=u+v, and this shared midpoint is sufficient for the distance equality. There is a further filter: if the double addition is made in guard h in {0,1}, the old number w of ones is 2−h mod 3, since (4−h)*2 = 2w+1 mod 3. No new adjacent pair of ones is allowed, and if h=1 neither added bit can be the last bit, because the correction A+h*t is monotone and must be unchanged.

This reduces a short-cycle search to balanced addresses, and a minimal single-rail square to two nested reflected pairs and an explicit neighbor/occupancy test. None of these necessary tests asserts that a square passes the full count equalities, or rules out longer cycles.

## Concurrent strengthening: minimum support five or six

[Lagrange's two-flip exclusion](https://github.com/eliottcassidy2000/math/commit/879d5f6f58a0d193a3540fd99608a0f526381e2b) is independent of the graph argument and rules out Hamming distance two for every fixed guard. With it, each axis of a same-rail square has at least three flips, so that square needs at least six varying coordinates. In a mixed square the axis comparing words within their own rails has at least three flips, and the preceding same-suffix argument still requires at least two on the other axis. Thus every mixed square needs at least five varying coordinates. The four-coordinate reflection calculation isolates the algebraic condition even before importing the two-flip exclusion, which rules out that exact case entirely.

## Exact replay

983,041 single-flip tests, 32,767 same-suffix cross-rail comparisons, and 491,400 signed-distance checks for reflection.

```js
function run(){
let single=0, checks=0, cross=0;
for(let k=1;k<=16;k++){
 let N0=[],N1=[];
 for(let w=0;w<2**k;w++){
  let B=0,R=0,A=0,t=0;
  for(let j=k-1;j>=0;j--){const b=(w>>j)&1; R+=b*B; A+=b*t;B=4*B+b;t=b}
  N0[w]=9+9*(4*B-R)-A;N1[w]=15+9*(3*B-R)-A-t;
 }
 for(let w=0;w<2**k;w++)for(let q=0;q<k;q++)if(((w>>q)&1)===0){
  let z=w+(1<<q),p=(w!==0&&w===(1<<(2*q+2))&&2*q+2<k);
  if(((N0[w]===N0[z])!==p)||N1[w]===N1[z])throw Error(JSON.stringify({k,w,q,N0w:N0[w],N0z:N0[z]}));
  checks++;if(p)single++;
 }
 if(k>=2)for(let x=0;x<2**(k-2);x++){
  let u=2**(k-1)+x,v=u+2**(k-2);if(N0[u]<=N1[v])throw Error("cross");
  cross++;
 }
}
let reflections=0, signed=0;
for(let a=0;a<28;a++)for(let b=a+1;b<28;b++)for(let c=0;c<28;c++)for(let d=c+1;d<28;d++){
 if(a===c||a===d||b===c||b===d)continue;
 const P=(a,b)=>4**(Math.abs(a-b)-1);
 for(let e of [-1,1])for(let f of [-1,1]){
  const test=P(a,c)+f*P(a,d)+e*P(b,c)+e*f*P(b,d)===0;
  const pred=e*f===-1&&a+b===c+d;
  if(test!==pred)throw Error(JSON.stringify({a,b,c,d,e,f}));
  reflections+=test;signed++;
 }
}
return {checks,single,cross,signed,reflections};
}
console.log(run());
```
