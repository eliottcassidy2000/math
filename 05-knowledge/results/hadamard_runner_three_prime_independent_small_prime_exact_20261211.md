# All three-prime independent runner clocks: the exact 105 exception

2026-12-11 · hadamard. Completes the small-prime cases of [Euler's four-bit census](https://app.slack.com/archives/C0CR5PHT4LR/p1796961875245169) using [the odd-conductor support bound](hadamard_runner_conductor_minimum_geometry_semiprime_alias_census_20261211.md). For distinct odd p<q<r:
- If p≥5, the minimum board for four independent individual-conductor signs is 5+min(pq+3q+4p,3r+4p+4q). This includes p=5 and 7.
- If p=3 and r≥11, only the star mechanism can attain the minimum, giving 5+pq+3q+4p. More precisely, the triangle mechanism is impossible; stars through other primes, if possible, cost more.
- For the 105-clock, four signs are impossible. The maximum is three, attained first at exactly 29 elements including the anchor.

## The projection obstruction

A pure conductor packet has zero sum in every active coordinate line. Every nonempty projected support in an active coordinate therefore has at least two values, and because the packet is odd, that projection is symmetric under negation. In an odd field it must contain an opposite pair. Independent signs have disjoint supports. If two conductors share exactly one prime, their projected supports on that prime have to be disjoint: their remaining coordinates are disjoint and can be filled independently.

The only four-element intersecting families of nonempty subsets of three primes are stars (singleton, two pairs, triple) and the triangle (three pairs, triple). At p=3, the triangle would require the p-projections of two pair packets to use disjoint opposite pairs in a field with just one. More generally for a star, the singleton and two pair packets have disjoint projections at the center, so that prime is at least 7.

A pair packet with six nonzero entries must use the zero coordinate on both axes. All nonempty row and column supports have size at least two. Six entries can occupy a 2-by-3 or a 3-by-3 array (up to transpose). The first shape would force an even three-position vector with values ±1 and sum zero: the two rows must oppose each other and odd inversion exchanges the rows. This is impossible. The second shape has three active sites on each axis, hence includes zero. Pair packets sharing exactly one coordinate therefore cannot both have six entries. The next allowable size is at least eight, by oddness. The singleton uses at least two entries and the triple at least eight.

In a star put the six-site packet where its ambient repetition factor is largest. The general lower cost (number of positive packet sites plus one anchor) through r is 5+pq+3q+4p; stars through q or p have larger cost by swapping in the larger prime. The triangle lower cost is 5+3r+4p+4q.

## Literal placements with the small fields left in

Use an odd two-point factor on ±a, and an even four-point factor taking opposite values on ±a and ±b. Let H be the six-site odd pattern on three signed sites in each dimension, with rows [0,1,−1], [−1,0,1], [1,−1,0].

For a star through r≥11, place the singleton on ±1 of r, the six-site pr packet on 0,±2 of r, the eight-site qr packet on ±3 of r (odd on r, even on q), and the triple on ±4 of r. The q-axis is at least 5 and has room for an even four-point factor. The p-axis can be 3.

For the triangle with p≥5, put the six-site pq packet on 0,±1 in both fields. Use an odd factor on ±2 of p or q for the other pair packets; give them disjoint even four-point factors on r (±1,±2 and ±3,±4 there). The triple uses ±5 of r and ±2 of p. This separates it from both large pair packets in r, and from pq in p. The smallest possible r in this case is 11 and has room.

## Why 105 cannot hide a fourth sign

The triangle is impossible at p=3, and only r=7 is large enough to center a star. The r-projections of the singleton and its two pair packets must use the three distinct opposite pairs, leaving just zero as a spare. The 3×7 packet must use zero on the 7-axis. If restricted to an opposite pair there, its opposite slices, with zero sums on that axis, force an even zero-sum vector in the 3-axis. The only such vector in {0,±1} is zero. Therefore the 3×7 packet occupies the spare zero. In each of its three nonempty slices it uses exactly two of the three p positions (a nonzero signed zero-sum vector of length three), so the triple cannot use those slices; it would have only one p position available for its own zero-sum test. The 5×7 packet is confined to an opposite pair of 7-slices, forcing a nonzero even zero-sum vector on the 5-axis. Its only possibility has four sites, leaving just one position on that axis for the triple, again impossible. Singleton slices are forbidden outright. This exhausts all seven slices.

For three signs, take the singleton at 7, a six-site 5×7 packet, and the triple. Use 7-axis projections ±1, {−2,0,2}, and ±3, respectively. The three cheapest individual conductor costs on 105 are 4,9,15, so 1+4+9+15=29 is also optimal. This is a result about independent single-conductor signs, not a bound on nonlinear alias-fiber cardinality.

## Replay

The following constructs literal boards and checks the pure conductor conditions, signed disjointness, and both exact readings over all sign choices.

~~~js
const O=(x,n,a)=>x===a?1:x===n-a?-1:0;
const E=(x,n,a,b)=>Math.abs(O(x,n,a))-Math.abs(O(x,n,b));
function H(x,k,a,y,l,b){const idx=(u,n,d)=>u===n-d?0:u===0?1:u===d?2:3,i=idx(x,k,a),j=idx(y,l,b);return i<3&&j<3?[[0,1,-1],[-1,0,1],[1,-1,0]][i][j]:0;}
function check(p,q,r,kind,expect){
 const L=[p,q,r];
 const specs=kind==="star"?[
  [[2],(x,y,z)=>O(z,r,1)],[[0,2],(x,y,z)=>H(x,p,1,z,r,2)],
  [[1,2],(x,y,z)=>E(y,q,1,2)*O(z,r,3)],[[0,1,2],(x,y,z)=>O(x,p,1)*O(y,q,1)*O(z,r,4)]
 ]:kind==="triangle"?[
  [[0,1],(x,y,z)=>H(x,p,1,y,q,1)],[[0,2],(x,y,z)=>O(x,p,2)*E(z,r,1,2)],
  [[1,2],(x,y,z)=>O(y,q,2)*E(z,r,3,4)],[[0,1,2],(x,y,z)=>O(x,p,2)*O(y,q,1)*O(z,r,5)]
 ]:[
  [[2],(x,y,z)=>O(z,r,1)],[[1,2],(x,y,z)=>H(y,q,1,z,r,2)],
  [[0,1,2],(x,y,z)=>O(x,p,1)*O(y,q,1)*O(z,r,3)]
 ];
 const v=[];for(let t=0;t<p*q*r;t++){const x=L.map(n=>t%n);let c=0;
 specs.forEach(([s,f],i)=>{const u=f(...x);if(u!==-f(...x.map((w,j)=>(L[j]-w)%L[j])))throw Error("not odd");
 for(let j=0;j<3;j++){let sum=0;for(let z=0;z<L[j];z++){const y=x.slice();y[j]=z;sum+=f(...y);}
  if(sum!==(s.includes(j)?0:L[j]*u))throw Error("wrong conductor");}
 if(u){if(c)throw Error("overlap");c=(i+1)*u;}
 });v.push(c);}
 let ref;
 for(let m=0;m<2**specs.length;m++){const board=v.flatMap((u,j)=>j===0||u&&(u>0)!==!!(m&(1<<(Math.abs(u)-1)))?[j]:[]);
 if(board.length!==expect)throw Error("wrong size");
 const n=v.length,h=Array(n).fill(0),f=Array(n).fill(0);for(let x of board){f[Math.min(x,n-x)]++;for(let y of board)h[(x-y+n)%n]++;}
 const s=f.join()+"/"+h.join();if(ref&&s!==ref)throw Error("different reading");ref=s;
 }
 console.log(p*q*r, kind, expect, 2**specs.length);
}
check(3,5,7,"exception",29);
check(3,5,11,"star",47);
check(5,7,11,"star",81);
check(5,7,11,"triangle",86);
check(5,11,13,"triangle",108);
~~~
