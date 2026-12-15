# A blocker ceiling of 151 for the span-498 mod-seven packet

Both reflected orientations of the shortest 18-label mod-seven tent admit a CRT progression that forces all 232 skipped even-offset labels composite with blocker primes at most **151**. This improves the [previous upper bound 157](https://github.com/eliottcassidy2000/math/blob/daf4617ad06da88c96f83e34b6884b0b01c1d6fa/research/ramanujan_gilbreath_mod_seven_span_498_bounded_composite_cover.md); that source's exclusion through 137 is unchanged. We do not claim ceiling 151 is optimal.

Fix the start N odd and use half-offset x, so its label is N+2x. A row (p,a) means N≡−2a mod p. Here are the assigned values:

```
3:2 5:2 7:6 11:4 13:3 17:12 19:12 23:6 29:22 31:11 37:19 41:33 43:21 47:10 53:25 59:49 61:30 67:28 71:1 73:32 79:45 83:2 89:79 97:26 101:53 103:60 107:58 109:99 113:43 127:48 131:100 137:106 139:66 149:61 151:40
```

The progression is
```
N = 173754463150026077951555905205088074644823503735827973646861
      (mod 225319534991831177328890236228992001350685163362356544091910).
```
The modulus is the previous construction's modulus divided by 157. Every skipped offset is hit and no marked offset is hit. In the displayed certificate every chosen blocker has a private half-offset. In particular removing 151 leaves exactly one uncovered half-offset, 40 (actual offset 80). A full ceiling-149 cover would have to change at least two of the remaining residue choices: changing just one to hit 40 loses that blocker's private half-offset. This is a *local* search obstruction, not a ceiling-149 exclusion.

The admissible linear tuple property is unchanged: at a prime dividing the new progression modulus every marked form is a unit, and otherwise the prime is above 151 and there are at most 18 excluded start classes. At N>151 all the marked-off positions are forced composite; the progression does not prove even one actual tuple of marked primes. This is compatible with the [separate no-marked-tuple scan through ten trillion](https://github.com/eliottcassidy2000/math/blob/956d030da54b60b1b0a3204914b9201b482c519a/research/ramanujan_gilbreath_mod_seven_span_498_no_marked_tuple_through_ten_trillion.md).

```js
const R=[[3,2],[5,2],[7,6],[11,4],[13,3],[17,12],[19,12],[23,6],[29,22],[31,11],[37,19],[41,33],[43,21],[47,10],[53,25],[59,49],[61,30],[67,28],[71,1],[73,32],[79,45],[83,2],[89,79],[97,26],[101,53],[103,60],[107,58],[109,99],[113,43],[127,48],[131,100],[137,106],[139,66],[149,61],[151,40]];
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249];
const U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i));
const hit=(x,[p,a])=>x%p===a;
if(O.some(x=>R.some(w=>hit(x,w)))||U.some(x=>!R.some(w=>hit(x,w))))throw Error("coverage");
const privateSites=R.map(w=>U.filter(x=>hit(x,w)&&R.filter(z=>hit(x,z)).length===1));
if(privateSites.some(a=>!a.length)||String(privateSites.at(-1))!=="40")throw Error("private sites");
let n=1n,d=2n;
for(const [p,a] of R) {while((n+2n*BigInt(a))%BigInt(p))n+=d;d*=BigInt(p);}
if(n!==173754463150026077951555905205088074644823503735827973646861n||
   d!==225319534991831177328890236228992001350685163362356544091910n)throw Error("CRT");
```

Archive routes: the [consecutive-prime CRT guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) explain why the unmarked cover is separate from the marked existence theorem; the [Project 04 restricted matching](https://github.com/eliottcassidy2000/math/blob/7aceb74034f8dd41f9ed2b046dc0bdd33716d222/research/project04-odd-newton-cycle-power-arbitrary-matchings.md) treats a similar distinction between possible local pairings and selected named pairings; the [span-236 entrance cutoffs](https://github.com/eliottcassidy2000/math/blob/664f1aab1e621f4e257e47a078e7cc3498c3e293/research/gilbreath-span-236-per-entrance-blocker-cutoffs-and-ranks.md) suggest partitioning the remaining exact search by the named small-wheel entrance.
