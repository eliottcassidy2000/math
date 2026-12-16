# Exact all-prime wheel scale for a mixed Pascal seam

Extend the [mixed-mask first-hit construction](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md) to every dyadic width b≥8. In the fixed-ratio family C=K=S, use an even-site alternating first mask on source letter 1, followed by the full mask on source letter 5. Thus the gaps are (2S,S) repeated k=b/2 times, then b copies of 6S. The first left-edge value strictly above 2S is 4S at depth b.

**Sharp for this one-parameter family.** The least positive scale S making all 2b+1 addresses admissible at every prime is
```
S = ( product of p ≤ 5b/4+1 except 3 )
    × ( product of 5b/4+1 < p ≤ 3b/2 with p ≡ 2 mod 3 ).
```
In particular 3 never divides the least scale. The maximum gap is 6S. This is not the all-ratio optimum: at b=8 the family pays 4620, whereas varying C/K gives 210. Nor does admissibility give actual consecutive primes.

## Proof

Scaling by a unit does not change whether a prime wheel is filled; multiplying the scale by that prime collapses all offsets to one class. So determine exactly the filled wheels of S=1. Its parity wheel fills, its ternary wheel does not, and every prime 5≤p≤b+1 fills because the full block has b+1 successive steps of 6, including both endpoints.

For odd p>b+1 subtract the seam address and divide by 3 modulo p. The full block visits 0,2,…,2b. In the remaining range p≤2b+1 its missing residues are precisely the odd integers from 2b−p+2 through p−2. The alternating block contributes the intervals [-k,0] and [r−k,r−1], where r=2/3 modulo p, taken in [0,p−1]. The first interval covers the upper end, leaving exactly the odds from L=4k−p+2 through U=p−k−2. Here k is even. If L>U, that is p≤5k/2+1, the wheel already fills.

Otherwise let p≡1 mod 3. Then r=(p+2)/3. Any wrap of the second interval lies above U, and its low part ends before U, so U is still missing. If p≡2 mod 3, then r=(2p+2)/3 and the second interval does not wrap. It fills all the remaining odds exactly when r−k≤L and r−1≥U. The first inequality is 5p≤15k+4, i.e. p≤3k; the second is p≤3k+5, redundant. Finally p>2b+1 cannot fill by cardinality. This proves the product formula and minimality. CRT picks one common origin over all relevant wheels, including at the seam.

## Integer replay

```js
const prime=n=>{for(let a=2;a*a<=n;a++)if(n%a===0)return false;return n>=2;};
let sizes=[];
for(let b=8;b<=2048;b*=2){
 let n=0;
 for(let p=2;p<=2*b+1;p++)if(prime(p)){
  let x=0,S=new Set([0]);
  for(let i=0;i<2*b;i++){x=(x+(i<b?(i%2?1:2):6))%p;S.add(x);}
  const bad=p!==3&&(p<=5*b/4+1||p<=3*b/2&&p%3===2);
  if((S.size===p)!==bad)throw Error(JSON.stringify([b,p,S.size,bad]));
  n+=Number(bad);
 }
 sizes.push(n);
}
if(String(sizes)!=="4,8,13,23,40,69,124,225,408")throw Error(sizes);
```
