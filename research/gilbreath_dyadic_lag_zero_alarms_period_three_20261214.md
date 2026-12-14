# Dyadic prime-color lags and zero alarms inside Gilbreath blocks

**Scope:** exact local certificates and model obstructions, not a proof for prime gaps. The starting moves are the [curried Pascal boundary](https://github.com/eliottcassidy2000/math/blob/fc9d398fc3355d1f7844c5ad36219fa55f32d602/research/gilbreath_four_zero_tile_curried_pascal_boundary_20261213.md) (simplex coordinates versus integer heights) and the [staircase address versus survival ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md). The inverse criterion of [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1#S1.Thmtheorem1.6) separately needs a height bound, exclusion of long zero blocks, and exclusion of long shallow {0,d} blocks.

## 1. Shift plus seeds, exactly

Let q_j be the consecutive odd primes, q_0=3; take normalized gaps x_j=(q_(j+1)−q_j)/2−1. Define c_j=[q_j≡3 mod 4]+j mod 2, S the left shift, Δ=1+S over F₂. Row i has parity Δ^(i+1)c, since x_j ≡ c_j+c_(j+1) and absolute differences reduce to XOR. For t=i+1, the parity b on L consecutive sites is determined by the first m sites of b and the L−m sites of (1+S^P)c, where P≥t is dyadic, m=P−t and L≥m. Indeed Δ^m b=Δ^P c=(1+S^P)c on the retained sites, and Δ^m is monic as a polynomial in S. Thus b is identically zero iff the first m seeds vanish and the color matches hold throughout. For P≥2 the alternating twist cancels in the matches. At m=0 there is no seed. One table screens the whole band of depths; it rejects both zero blocks and even-d two-valued blocks when a mismatch occurs (the converse does not certify the heights). A uniform bound on even runs at fixed i≥1 cannot hold by [Shiu's consecutive-prime strings theorem](https://doi.org/10.1112/S0024610799007863), applied mod 4. The alternating twist contributes zero after two differences.

## 2. Odd height: an exact zero alarm

In a *candidate* {0,d} block with odd d, the parity word b determines every descendant whose full ancestry lies inside the block: the descendant row is exactly d·Δ^r b in integer arithmetic. In particular a match of b with its dyadic P-shift over L sites produces L actual zeros at depth r=P. Given the no-L-zeros premise, this rules out the candidate, including mixed parity. For non-dyadic r apply the same shift-plus-seed test to b; for dyadic r the top prime-color stencil is (1+S^r)Δ^t c. This is a rejection test for hypothesized integer heights, not an unconditional claim that the parity stencil produces an actual zero in the prime array. For even d the parity word does not encode the block; one would need x/d, if known, as the digit word.

**Sharp local rigidity for L=2.** A binary block b of length at least four has no 00 anywhere in rows 0, 1 and 2 if and only if it is a factor of the period-three word 011011…. Row 0 disallows 00. Row 1 disallows 111 in b. Row 2 disallows 0101 and 1010 in b. Any 010 in a word of length at least four has a left or right neighbor: one extension creates 00, the other an alternating quadruple. Thus every length-three window has exactly two ones. Subtraction of adjacent window sums gives b_(j+3)=b_j. Conversely Δ rotates the three phases (011→101→110→011 for the left-shift convention), so later rows add no constraints. Length three cannot suffice: 010 passes all available rows. Two rows do not suffice even for arbitrarily long words, as shown by the alternating word. Multiplying by any odd d yields the corresponding exact integer classification on {0,d}.

**Why the actual large-L criterion does not force a period-three carrier.** For each L≥2 choose a primitive α in F_(2^L), and A nonzero. Then b_j=Tr(Aα^j) has no L consecutive zeros: the L consecutive powers starting at any j form a basis and the trace pairing is nondegenerate. Δ replaces A by A(1+α), nonzero, so the same assertion holds at every depth. The family has exact spatial period 2^L−1 (otherwise (α^s−1)A would pair to zero with a basis). Scaling by an odd d gives unbounded two-valued model blocks passing every internal zero alarm at window L. In this model the longest zero run is exactly L−1: the first L−1 trace equations have a nonzero solution, and every nonzero A occurs under spatial shifts. This is not a prime construction.

## Replay

131,056 words of lengths 4–16 verified the three-row equivalence. The first 100,001 odd primes (ending at 1,299,743) independently reproduce longest even/zero runs 16/14, 16/16, 15/15, 29/29, 15/15 at normalized depths 7, 31, 127, 128 and 511. The fixed finite scan's longest block {0,d} with odd d≥3 and with d present is length 17, at depth 29, zero-based gap index 95,780, d=3. These figures do not supply any of the required uniform prime-array bounds.

```js
const dx=a=>a.slice(1).map((x,j)=>x^a[j]);
const pass=a=>!a.some((x,j)=>j&&x===0&&a[j-1]===0);
for(let n=4;n<=16;n++) for(let k=0;k<2**n;k++){
  const a=Array.from({length:n},(_,i)=>(k>>i)&1),b=dx(a);
  const period3=[0,1,2].some(s=>a.every((x,j)=>x===+((s+j)%3!==0)));
  if((pass(a)&&pass(b)&&pass(dx(b)))!==period3) throw Error([n,k]);
}
const sieve=new Uint8Array(1300000),p=[];
for(let q=2;q<sieve.length;q++)if(!sieve[q]){
  if(q>2)p.push(q);
  if(p.length===100001)break;
  for(let k=q*q;k<sieve.length;k+=q)sieve[k]=1;
}
let a=Int32Array.from(p.slice(1),(q,j)=>(q-p[j])/2-1),best=[0];
for(let i=0;i<512;i++){
  let e=0,z=0,em=0,zm=0,zeros=0,len=0,d=0;
  for(let j=0;j<a.length;j++){
    const x=a[j];
    e=x%2===0?e+1:0; z=x===0?z+1:0; em=Math.max(em,e); zm=Math.max(zm,z);
    if(x===0){zeros++;len++;}
    else if(x%2&&x>=3){len=(d===x?len:zeros)+1;d=x;zeros=0;}
    else{zeros=0;len=0;d=0;}
    if(d&&len>best[0])best=[len,i,j-len+1,d];
  }
  if([7,31,127,128,511].includes(i))console.log(i,em,zm);
  for(let j=0;j<a.length-1;j++)a[j]=Math.abs(a[j+1]-a[j]);
  a=a.subarray(0,a.length-1);
}
console.log(best);
```

## Proof routes not to conflate

The [cap-two first-hit transfer](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) needs a valid small-height strip then tests marked XOR contacts. The [cap-three first-failure test](https://github.com/eliottcassidy2000/math/commit/85e5e3a10ece218338f1bb3ea7d497f8657448eb) requires the actual capped strip and wall restart. A [controlled common-driver reset](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a) answers a distinct question about which driver choices can merge a height interval. The present test assigns a rejection stencil to a possible tower block; neither this nor a chosen reset supplies its prime-side premise.
