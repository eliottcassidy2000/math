# Two adjacent full Gilbreath jets have a six-way actual consecutive-prime alias

Two marked, adjacent depth-five apex jets need not determine a seven-prime block up to translation, even when every polynomial degree is available and all comparisons on both original windows are strict. This is an actual counterpart of the [simultaneous formal Lucas blindness and linear guard law](https://github.com/eliottcassidy2000/math/blob/282e2461588a186fe4f64b5436cb96c04a35282a/research/gilbreath-full-jet-simultaneous-lucas-blindness-and-sharp-linear-padding.md), not a claim that the full formal worst-case padding transfers to primes.

In each row below, the seven consecutive primes have offsets (0,12,36,h,80,90,110) from the start p. The signed stencil in each six-site window is the same across all six rows (including its orientation in each window), with only relative positions {0,1,4,5} nonzero. Thus across the two windows only the third zero-based site, h, is unseen.

| Start p | Hidden offset h |
|---:|---:|
| 3,531,797 | 44 |
| 8,497,571 | 68 |
| 10,495,481 | 38 |
| 12,511,007 | 42 |
| 19,397,747 | 66 |
| 38,037,737 | 50 |

An earlier two-way witness starts at 50,929 and 56,569 with common visible offsets (0,22,28,42,60,64) and distinct hidden offsets 40 and 30. The blocks beginning at 1,305,149 and 2,605,529 also collide even if both the starting-prime residue and the hidden offset residue mod 30 are supplied. Their common visible offsets are (0,2,14,80,84,98); the hidden offsets are 20 and 50. In every case the jets refer to translating the already centered tape by a common formal variable. Absolute jets with the original start built into the input are not claimed equal.

## Why all degrees miss the same prime

Within a strict chamber, the signed forward comparison stencil determines the apex. For a polynomial of positive degree and positive leading coefficient, insert centered offsets x_j into f(P+x_j) and send P to positive infinity. The constant-in-x leading term cancels and the first surviving leading term on every comparison is the original strict linear comparison times the same positive factor, by induction through the rows. Thus the signs stabilize at the original signs. Multiplying a polynomial by −1 before taking absolute differences covers negative leading coefficient, and constant input gives zero. Matching all visible offsets and all signed coefficients therefore matches the full eventual polynomial profiles. The two windows start at sites 0 and 1; starting at sites 0 and 2 on an eight-site tape instead gives a clean bank covering every index by the Lucas parity criterion. The choice of neighboring mark, not just the query count, matters.

## Census and exact replay

Among the 3,001,134 primes at most 50,000,000, exactly 64,698 qualifying seven-prime blocks have both strict flat four-slot stencils. Grouped by the two signs and their six visible offsets, there were 45,408 signatures, with 40,933 / 3,716 / 635 / 104 / 17 / 3 signatures carrying respectively one through six **distinct** hidden offsets. This census is restricted to the two flat stencils, not all possible colliding jets. The longest run of consecutive starts with a strict flat stencil in each width-six window has nine starts (14 consecutive primes), first at 2,500,273. No run had ten starts within this range.

```js
const N=50000000, composite=new Uint8Array(N+1);
for(let q=2;q*q<=N;q++)if(!composite[q])
  for(let x=q*q;x<=N;x+=q)composite[x]=1;
const p=[2];
for(let x=3;x<=N;x+=2)if(!composite[x])p.push(x);
function signAt(i){
  let a=p.slice(i,i+6), S=[],v=[1];
  for(let h=0;h<5;h++){
    const b=a.slice(1).map((x,j)=>x-a[j]);
    if(b.includes(0))return 0;
    S.push(b.map(Math.sign));
    a=b.map(Math.abs);
  }
  for(const s of S.reverse()){
    const u=Array(v.length+1).fill(0);
    for(let j=0;j<v.length;j++){
      const z=s[j]*v[j];u[j]-=z;u[j+1]+=z;
    }
    v=u;
  }
  return [-1,0,0,-1,1].every((x,j)=>v[j+1]===x*v[0])?v[0]:0;
}
let groups=new Map(), prev=signAt(0), blocks=0, run=0, best=0;
for(let i=0;i+5<p.length;i++){
  const next=i+6<p.length?signAt(i+1):0;
  run=prev?run+1:0;best=Math.max(best,run);
  if(prev&&next){
    const L=p.slice(i,i+7).map(x=>x-p[i]), h=L.splice(3,1)[0];
    const key=[prev,next,...L].join();
    if(!groups.has(key))groups.set(key,new Map());
    const heights=groups.get(key);
    if(!heights.has(h))heights.set(h,p[i]);
    blocks++;
  }
  prev=next;
}
const hist=[0,0,0,0,0,0,0];
for(const lifts of groups.values())hist[lifts.size]++;
if(p.length!==3001134||blocks!==64698||groups.size!==45408||
   best!==9||hist.join()!=="0,40933,3716,635,104,17,3")throw Error("census");
```

## A conditional residue-guard obstruction

Even supplying **all seven residues mod any fixed M** would not be enough uniformly, under Dickson's conjecture. Take the early pair of offset lists with h=30,40 and multiply every offset by M; positive scaling preserves its strict signs. Their union before scaling has eight points and occupies just 1,2,4,5 residue classes mod 2,3,5,7, respectively. It is admissible, and remains so after scaling. Fix the *same* start class mod M coprime to M for both patterns. For each unwanted integer offset between the endpoints of a pattern choose a different prime larger than the entire span and M, and force that offset composite via CRT. These congruences leave every desired offset coprime to their moduli; the resulting affine forms are admissible at the auxiliary primes and at every other prime by the original admissibility. Dickson would supply infinitely many starts for each pattern in these progressions. Thus actual consecutive-prime realizations can conditionally agree on the full jets and every supplied modular coordinate, while their (integer) centered tapes differ. This separates “consecutive” from “addressed” as in the [two-gap first-row inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md). The conditional extension is not needed for any finite witness above and gives no leading-wall conclusion.
