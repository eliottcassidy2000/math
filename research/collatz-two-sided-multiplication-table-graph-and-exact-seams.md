# The two-sided Collatz table graph and its exact shared squares

There is one outgoing arc per node and every odd multiplication-table size labels exactly one arc. This is a graph construction and an exact overlap calculation, not a proof or disproof of [positive Collatz](https://arxiv.org/abs/1909.03562).

## Nodes, arcs, and the two charts

Use signed integer nodes x, with one map T(x)=x/2 for even x and T(x)=3x−1 for odd x. The arc x→T(x) carries the multiplication table modulo |4x−1|. On the positive x shore this is the 3x−1 dynamics and the table sizes are 3 mod 4. On the negative x shore put n=−x to get the usual 3n+1 dynamics and sizes 1 mod 4. Thus the examples 1→2, 2→1, 3→8, 4→2 use tables 3, 7, 11, 15 on the minus shore. The modulus-one table is the zero self-loop. It shares a geometric origin with both sides but is not reached by their nonzero directed orbits.

For clarity the plus cycle can use the shared magnitude-node names 1,4,2 or the comparison labels 3,15,7 obtained by writing 4n−1 for those nodes. Its *actual arc-table sizes on the 1-mod-4 shore* are 5,17,9. This keeps the node comparison numbering and the two disjoint arc-table families distinct.

```mermaid
flowchart LR
  M1["minus: 1"] -->|mod 3| M2["minus: 2"]
  M2 -->|mod 7| M1
  M3["minus: 3"] -->|mod 11| M8["minus: 8"]
  M4["minus: 4"] -->|mod 15| M2
  Z["0"] -->|mod 1| Z
  P1["plus: 1"] -->|mod 5| P4["plus: 4"]
  P4 -->|mod 17| P2["plus: 2"]
  P2 -->|mod 9| P1
```

## Exact normalized square overlap

Draw the table modulo a at input coordinates (i/a,j/a) on the unit torus. Its value is ij/a modulo one. If d=gcd(a,b), common square positions are (u/d,v/d) with u,v modulo d. At these positions the two value labels are (a/d)uv/d and (b/d)uv/d modulo one. Therefore the common square positions number d², and their value labels agree exactly when
```
d divides ((a−b)/d) u v.
```
Writing h=d/gcd(d,(a−b)/d), the count is (d/h)² times the sum of gcd(u,h) over u mod h. The sum formula includes the zero residue. This also supplies the exact matching subboard, not just a carrier size.

The signed arc-table address m=4x−1 evolves by E(m)=(m−1)/2 at even x and O(m)=3m−2 at odd x. In either case gcd of the consecutive addresses is one. Thus directly overlaying two consecutive tables can identify only the origin in this aligned, residue-faithful drawing. A larger honest seam uses the canonical reduction maps from the multiplication table modulo lcm(a,b); at consecutive arc sizes it is the CRT product table modulo ab. Among ordinary common multiple tables with both canonical reductions, this is minimal. Put that seam *on the incident pair of arcs*, not in the outdegree-one graph as another outgoing arc.

## Contact returns at later times

Follow a fixed finite word with e even and o odd steps. There is an exact address update m'=(3^o m−K)/2^e. Start at K=0; an E step adds 2^e to K, then increments e; an O step changes K to 3K+2^(e+1). Therefore gcd(|m|,|m'|)=gcd(|m|,K), giving every overlap size by one greatest common divisor. As the seed varies on either shore over a fixed feasible word, its allowed parity addresses constitute one residue class modulo a power of two: at each step the numerator has odd coefficient of x, so the next parity condition either contradicts or refines the prior class. Hence each odd divisor of K occurs as the *exact* gcd for infinitely many seeds on either side, by CRT modulo the odd part of K.

The first nontrivial contacts are two steps away:
- EE gives K=3. When d=3 there are nine aligned positions but only the five axis labels agree. Example: sizes 15 and 3.
- EO gives K=7. When d=7 the full 49 labels agree exactly at signed m≡7 mod 49; otherwise the 13 axis labels agree. Examples: sizes 791 and 1183 agree fully, while sizes 119 and 175 agree just on the axes.
- OE gives K=3. When d=3 the full nine labels agree exactly at signed m≡3 mod 9; otherwise the five axis labels agree. Example: sizes 75 and 111 agree fully.
- OO is impossible, because an odd step lands at an even integer.

For example in OE one has m'=(3m−3)/2, so m'−m=(m−3)/2; and the overlap test at d=3 is divisibility by 9. For EE, m'−m=−3(m+1)/4, where m divisible by 3 makes the third-adic valuation exactly one. Signs do not affect divisibility on a single shore.

An obstruction to a residue-only descent argument is explicit. For any fixed modulus R and any k, choose a signed x=1+2^k R t with |t| large on the desired shore. The first k two-step blocks are OE, and their bookends remain x≡1 mod R. Nonetheless each bookend increases in magnitude: after j blocks its displacement from 1 is 3^j 2^(k−j) R t. Thus any fixed residue-only score at these bookends misses arbitrarily long true rises, on both shores. This constructs finite segments, not an infinite integer survivor, and it does not exclude using growing moduli or retaining the full heights.

## Connections reused

The [synchronized two-tile crossing](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_two_tiles_wedge_synchronized_crossing_20261209.md) warns that synchronized modular data do not certify actual descent. The [stabilized-address wedge](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_stabilized_address_wedge_and_sliding_width_20261209.md) separates the itinerary from the address carrying its affine offset. The [paired tournament tilings and signed wedge](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md) distinguish coincident square positions from coincident named values. Here that is exactly the distinction between d² geometric sites and the subset satisfying the value congruence. The [Collatz same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) supplies the starting mechanism; its missing uniform descent bound remains missing.

## Replay

Checks 1,001 signed seeds for first- and second-step overlap, 351 pairs of small odd tables, and the four displayed witnesses.

```js
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b];}return a;};
const step=x=>x%2===0?x/2:3*x-1;
function signature(m,n){
 const d=gcd(m,n),k=(m-n)/d,h=d/gcd(d,k);
 let brute=0;for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(k*i*j%d===0)brute++;
 let sum=0;for(let i=0;i<h;i++)sum+=gcd(i,h);
 if(brute!==d*d/(h*h)*sum)throw Error("count");
 return brute;
}
let paths=0;
for(let x=-500;x<=500;x++){
 const y=step(x),z=step(y),m=4*x-1,n=4*y-1,p=4*z-1;
 if(gcd(m,n)!==1)throw Error("adjacent");
 const K=x%2?3:y%2?7:3;
 if(gcd(m,p)!==gcd(m,K))throw Error("two steps");
 signature(Math.abs(m),Math.abs(p));paths++;
}
let tables=0;for(let m=1;m<=51;m+=2)for(let n=m;n<=51;n+=2){signature(m,n);tables++;}
for(const [m,n,s] of [[15,3,5],[75,111,9],[791,1183,49],[119,175,13]]){
 if(signature(m,n)!==s)throw Error("example");
}
```
