# Gap cap ten: a surviving even carry and a 31-gap bound for height three

For true consecutive-prime windows above 3, write a for their half gaps and D for absolute neighbor difference. [The cap-six formula](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md) gives a Pascal bank of extremal flags when a row is capped at 3. At ordinary cap ten it applies after exactly two folds, but the extremal flags now include *zeros*. The resulting even carry actually occurs in the real prime tape, with mixed initial parity and parity surviving until depth eight.

## Modulo 3, cap eight closes and cap ten changes alphabet

For primes above 3, nonzero half-gap residues modulo 3 must alternate (ignoring multiples of 3): each step must go between the two nonzero classes. Thus consecutive half gaps that have the same nonzero residue are impossible.

At ordinary cap eight, D a cannot have height 3: the only way is the pair 1 and 4, both 1 mod 3. Hence D a is capped at 2; an apex 2 requires every entry of D a even by maximal-height propagation. This means the original a has constant parity. In the even case the half gaps alternate 2,4, so D a is constant 2 and D²a vanishes. In the odd case only ordinary gaps 2 and 6 occur. By [Hardy's cap-six list](https://github.com/eliottcassidy2000/math/blob/1d536d2b5d6a85829aa830228aef24871ed03ea5/research/hardy-gilbreath-cap-six-eight-hot-prime-words.md), every cap-eight prime window above 5 of width at least five thus has binary apex. This conclusion was also obtained independently by [Riemann](https://github.com/eliottcassidy2000/math/blob/f4cc266b7ad736bcb7c7203b8e8c2035bca4d237/research/riemann-gilbreath-real-prime-caps-eight-ten.md).

At ordinary cap ten, b=D a belongs to {0,1,2,4}. Height 3 would require 1 and 4 or 2 and 5, each disallowed by the same modulo-3 argument. A b-height of 4 means a neighboring 1,5 pair, and neither b adjacent to that 4 can be zero: it would mean adjacent equal half gaps 1,1 or 5,5. Therefore c=D²a is capped at 3. Moreover, c=3 precisely at b-seams 1,4 or 4,1. A b-pattern 4,1,4 is impossible because both outer edges require a endpoints in {1,5} while the middle edge has difference 1. Thus c cannot have three successive heights of 3.

## Exact even carry and a consecutive-prime witness

If the first all-even row of the c-triangle is at depth s>0, let m=length(c)−s. Its apex is 2 times the XOR, over j a binary submask of m, of the condition that every c-entry on [j,j+s−1] is in {0,3}. The s=0 case is ordinary binary Pascal on c/2. This follows directly from the cap-three formula. In contrast to the input cap-six gate, a flag now means **0 or 3**, so banning long runs of 3 alone cannot settle this case.

The actual consecutive primes
    39181,39191,39199,39209,39217,39227,39229,39233,39239,39241
give half gaps (5,4,5,4,5,1,2,3,1), first row (1,1,1,1,4,1,1,2) and second row (0,0,0,3,3,0,1). The c-parity first dies at s=6, at the singleton apex. Of the two marked length-six intervals just the first passes the {0,3} test, giving apex 2. A scan through 10,000,000 verified the formula on 111,710 cap-ten prime windows with at least three gaps. This is a witness against carrying the cap-eight cutoff over to cap ten, not a uniform cap-ten cutoff.

## Sharpened wheel bound for the odd carry

An apex 3 with at least three half gaps occurs exactly when b lies entirely in {1,4} and its integer apex is odd. Necessity follows from maximal-height propagation in c: all c labels must be 0 or 3 with at least one 3; taking one backward step then forces all b labels to 1 or 4. Conversely c is then a scaled binary tape. The parity test on c/3 is equivalent to the original apex parity.

The wheel modulo 510510=2·3·5·7·11·13·17 allows such b-paths of length at most 32 input half gaps. Of those paths, none of width 32 has odd apex; the maximum odd height-three width is 31. Hence for **actual prime windows starting above 17**, height 3 at cap ten is impossible from width 32 onward. This tightens Riemann's 41-gap wheel bound; 31 is sharp for this wheel, not asserted sharp for primes. Replay (including the empty initial path in the visit count):
```js
const W=510510, P=[2,3,5,7,11,13,17], good=x=>P.every(p=>x%p);
let count=0, max=0, hot=0;
function walk(x,last,a,bits){
  if(a.length>32) throw Error("width exceeds bound");
  count++; max=Math.max(max,a.length);
  const m=a.length-3;
  if(m>=0){let f=0;
    for(let j=m;;j=(j-1)&m){f^=bits[j];if(!j)break;}
    if(f)hot=Math.max(hot,a.length);
  }
  for(let h=1;h<=5;h++) if(good(x+2*h)){
    let k=a.length, d=k?Math.abs(a[k-1]-h):0;
    if(k&&d!==1&&d!==4)continue;
    a.push(h);if(k>=2)bits.push(+(d!==last));
    walk(x+2*h,d,a,bits);
    if(k>=2)bits.pop();a.pop();
  }
}
for(let x=0;x<W;x++)if(good(x))walk(x,0,[],[]);
if(count!==1185635||max!==32||hot!==31)throw Error([count,max,hot]);
```
The wheel only excludes incompatible endpoints; it does not certify primality or adjacency. The even carry shown above remains a separate issue.
