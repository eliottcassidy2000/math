# The zero-transcript residue obstruction is an exact wheel-component problem

[Erdős’s zero-exit AND construction](https://github.com/eliottcassidy2000/math/blob/905120592c75ea360163998fbae00f9a8a8294b837/research/erdos-gilbreath-exact-and-fixed-wheel-and-gap-obstruction.md) shows that all k optional marked points and the final point must occupy one class modulo four if all possible first exits have parity zero. It gives sharp residue obstructions at physical gap caps 6 and 8. The same argument admits an exact rollover law for every odd wheel W and every gap cap G.

Let J(W) be the largest cyclic gap between adjacent reduced residues modulo W, measured in integer sites. Put h=floor(G/4). Then:
- If h>=J(W), arbitrarily many consecutive marks are allowed by the residue restriction.
- If 1<=h<J(W), the exact maximum number of internal gaps is the longest cyclic run of adjacent reduced-residue gaps at most h.
- At h=0 there are no internal gaps.

The first bullet concerns the residue model only. It is **not** a construction of an old edge that realizes the required zero exits at that cap.

## Reduction and sharpness

Write the forced class as x=x0+4i. Since W is odd, choose c with 4c congruent to x0 modulo W. Then gcd(x,W)=gcd(i+c,W), and a physical gap at most G exactly gives an index jump at most h. Thus the candidate sites are a translate of the reduced-residue wheel along the integer line. Skipping candidate sites never crosses a gap between two consecutive survivors larger than h. Within each connected chain of the survivor graph, taking every survivor maximizes the number of gaps. If no barrier remains, the periodic survivor chain continues indefinitely. This proves both directions and gives the explicit witness for the modular condition by taking the maximizing uninterrupted survivor run.

For example, at cap 8 the mod-15 wheel has exactly five allowable internal gaps, recovering the small obstruction. At cap 12 this obstruction disappears entirely on mod 15: the period has no reduced-residue gap larger than three. On mod 105 the same cap 12 allows at most 19 internal gaps, and cap 16 at most 45. Unbounded residue length then starts at cap 20.

| wheel through odd prime | W | J(W) | first unbounded physical cap | max gaps at cap 4(J−1) |
|---:|---:|---:|---:|---:|
| 3 | 3 | 2 | 8 | 1 |
| 5 | 15 | 3 | 12 | 5 |
| 7 | 105 | 5 | 20 | 45 |
| 11 | 1,155 | 7 | 28 | 427 |
| 13 | 15,015 | 11 | 44 | 3,625 |
| 17 | 255,255 | 13 | 52 | 78,397 |
| 19 | 4,849,845 | 17 | 68 | 1,638,327 |

## Constant-gap obstruction versus variable gaps

If all k internal gaps equal the same positive G0 and k+1 is at least the largest prime dividing W, then G0 must be divisible by W. Otherwise for a prime q dividing W but not G0, the first q points visit all q residue classes. Since the zero-exit parity condition also forces 4|G0, **G0>=4W** for that subclass. This explains why Erdős's constant optional gaps 4W are sharp for unbounded order within that design, even though the residue-only variable-gap threshold is 4J(W). The remaining question is whether the actual integer AND cooling can use variable gaps close to that smaller threshold.

## Exact short replay
```js
let W=1,out=[];
const primes=[3,5,7,11,13,17,19];
for(let t=0;t<primes.length;t++){
 W*=primes[t];const sieve=new Uint8Array(W+1);
 for(const q of primes.slice(0,t+1))for(let j=0;j<=W;j+=q)sieve[j]=1;
 let last=1,d=[];for(let i=2;i<W;i++)if(!sieve[i]){d.push(i-last);last=i;}
 d.push(W+1-last);
 let J=0;for(const a of d)J=Math.max(J,a);
 const check=h=>{let i=d.findIndex(x=>x>h),run=0,best=0;
  for(let k=1;k<=d.length;k++){run=d[(i+k)%d.length]<=h?run+1:0;best=Math.max(best,run);}
  return best;
 };
 out.push([J,check(J-1)]);
 if(W===105&&(check(3)!==19||check(4)!==45))throw Error("105");
}
if(JSON.stringify(out)!=="[[2,1],[3,5],[5,45],[7,427],[11,3625],[13,78397],[17,1638327]]")throw Error("census");
```

## The sharp modular cap can be attained on the optional block

There is a distinction between bounding the whole tape and bounding only the optional block (including its first bridge from the anchor). The smaller cap **4J(W)** is attainable on the latter while keeping an exact height-2 AND table, by allowing the old anchor to retain its larger gap cap.

Here is a direct variable-gap extension of Erdős's anchor. Put B=2W. Take **any** list of k+1 positive even half-gaps whose sum T is at least 2B+2. Prescribe Erdős's old edge with initial driver B and with b=T−B−2 isolated ones at positions jM−1 as in his construction. Here b is positive even, and take the power of two M with M−1 >= (T−2)k+1. The same inverse Pascal argument constructs that edge with old physical gap cap 4W+2 and wheel residues ±1; it has the same possible nonbinary first bottom as his anchor.

The full omission gives entering height T. It spends B then all b unit drivers and ends at 2. Any proper composition of the variable list has a first part x in [2,T−2], even, so its height after the initial driver is |x−B|<=b. If positive it is even, reaching 1 by tap b−1; if zero it reaches 1 at the first tap. In each case it leaves a plateau of at least M−1 ones, followed by a binary suffix. The remaining at most k lanes have heights bounded by T, so the same linear binary-reserve lemma cited by Erdős certifies the remaining exits. All composition parts are even; the parity calculation in the cited proof uses only this evenness, M>k, and the even number b of taps, not equality of the parts. Consequently every proper exit is exactly zero.

Now choose the k+1 parts by following adjacent survivors in the forced class modulo four starting at the last anchor point, after translating the entire anchor if needed. This point is a unit modulo W. The optional block can be chosen before fixing the anchor length: its step pattern depends only on the starting residue modulo W, not on x0 modulo four, since the step is always four times an integer. The anchor's final residue can be made +1 for either parity of the number of its nonzero slots: start in either +1 or −1 and take the first nonzero slot with the corresponding sign. Hence choose the optional pattern from +1, use its T to build the anchor, and choose the anchor's starting sign to end at +1. Every optional physical gap is then <=4J(W). For sufficiently large k, T>=2(k+1) >= 2B+2 automatically.

This closes the sharp **optional-block** cap at arbitrary order. It does not lower the cap on the whole synthetic tape: the old anchor still uses gaps up to 4W+2. Neither form gives a consecutive-prime realization.
