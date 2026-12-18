# Actual consecutive-prime cubic-moment collision at the sharp gap cap 42

At width seven, ignoring the prime-2 start, take these eight consecutive primes in each row:
```
54943387 54943411 54943451 54943463 54943477 54943489 54943529 54943531
2064089407 2064089431 2064089473 2064089479 2064089501 2064089507 2064089549 2064089551
```
Their cumulative half-offsets are
```
0 12 32 38 45 51 71 72    apex 1
0 12 33 36 47 50 71 72    apex 7.
```
They share the pins (0,12,71,72), all first three exact free-offset moments (166,7094,311416), and the tape `+-+-+-/+-0++/+-+-/+0-/-+/-`, including its two ties. The largest ordinary gap across the pair is **42**. This is smaller than the cap 44 for the prior [span-65 actual pair](https://github.com/eliottcassidy2000/abstract-structures/blob/467eaf5c3009c87902387247f2f78c7d624521e2/abstract-concepts/gilbreath-actual-prime-cubic-moment-collision-span65.md); shorter span is not the same as smaller largest gap.

**Optimality.** I independently reproduced [Gauss's tied gap census](https://github.com/eliottcassidy2000/math/blob/d7c5bc0e304804d4e87f7c30b613dbebff2d21c1/research/gilbreath-width-seven-exact-collision-gap-caps.md): the unfiltered sharp half-gap is 20, but both cap-20 pairs are inadmissible modulo 3. The first jointly admissible half-gap cap is 21, with just the displayed pair and its reflection. The census uses the [tetrahedral centered-moment coordinates](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md), retaining zero signs and zero tetrahedral product. A window starting at 3 cannot be an exception: its eight-prime half-span is 10, below the unconditional tied minimum 63. Thus the prime-window optimum is exactly 42 when ties can be recorded. This does not address the strict threshold beyond the [known local lower bound of 110](https://github.com/eliottcassidy2000/math/blob/51aa7e92fa8f5695b91ac6859075e99f73920d7d/research/gilbreath-width-seven-moment-collision-sharp-gap-caps-35-55.md), nor the wall of Gilbreath's conjecture.

## Independent verification

```js
const U=[[0,12,32,38,45,51,71,72],[0,12,33,36,47,50,71,72]], starts=[54943387,2064089407];
function prime(n){
 if(n<2||n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
for(let i=0;i<2;i++){
 const X=U[i],p=starts[i];
 const actual=Array.from({length:145},(_,d)=>p+d).filter(prime);
 if(String(actual)!==String(X.map(x=>p+2*x)))throw Error("not consecutive");
 const M=[1,2,3].map(k=>X.slice(2,6).reduce((s,x)=>s+x**k,0));
 if(String(M)!=="166,7094,311416")throw Error("moments");
 let y=X.slice(1).map((x,j)=>x-X[j]),t=[];
 if(Math.max(...y)!==[20,21][i])throw Error("cap");
 while(y.length>1){
  const z=y.slice(1).map((x,j)=>x-y[j]);
  t.push(z.map(x=>x<0?"-":x>0?"+":"0").join(""));
  y=z.map(Math.abs);
 }
 if(t.join("/")!=="+-+-+-/+-0++/+-+-/+0-/-+/-"||y[0]!==[1,7][i])throw Error("tape");
}
```

The targeted scan considered all four oriented shapes for starts through 20 billion. It found 237, 496, 218 and 481 all-marked-prime placements in the four shapes (in the order of the two boards below followed by their reflections); the numbers of consecutive placements were 1, 3, 2 and 2. The scan used a CRT wheel through 23, then prime divisibility through 997, and strong probable-prime tests at the first seven prime bases, which are [deterministic below the published strong-pseudoprime bound](https://cacr.uwaterloo.ca/hac/about/chap4.pdf#page=9). Trial division independently certified every integer of the eight selected placement intervals. The scan is not required for optimality: the finite shape lower bound and one verified pair suffice.

## Different alignment thresholds at the minimum cap

Take the representatives A=(0,1,21,27,34,40,60,72), B=(0,1,22,25,36,39,60,72). Let d be the signed displacement of B relative to A in half-units. The only overlap-consistent shifts through |d|≤72 are d=±72 (one shared endpoint), and both fail the prime wheel. For nonoverlap, the combined 3- and 5-wheels require d≡0 mod 15. At 7 the allowed residues are 0,4,5; at 11 and 13 every shift passes, and primes>16 cannot be filled. Thus the exact local criterion is |d|>72 and d≡0,60,75 mod 105. The least ordinary start distances are 150 with A first, and 210 with B first; simultaneous reflection exchanges those two order results. Under Dickson, guard primes beyond the full joint span would realize each allowed fixed spacing, by the same [joint CRT argument used at span 150](https://github.com/eliottcassidy2000/math/blob/8593dbc7bf4abbc1d96d219020652bdb835e6256/research/weil-gilbreath-span-150-joint-prime-wheel-and-density.md). The verified actual starts above are not claimed at these minimal separations.
