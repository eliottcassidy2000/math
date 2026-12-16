# The two most expensive Gilbreath read budgets at each binary scale length

The [Rule 90 scale spectrum](https://github.com/eliottcassidy2000/math/blob/aa40c9715cd6d875f36dc4cd68458b4611554bb5/research/gilbreath-rule90-scale-spectrum-exact-popcount-polynomial.md) gives the typical and mean read budgets. The extreme budget behaves differently on odd and even bit lengths. Fix bit length m, so 2^(m−1)≤s<2^m. For the [two-value tape read model](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md), put Q(s)=2^popcount(3s)−2 minus the central-mark discount. The discount is 2^popcount(s) if s has no adjacent ones, and zero otherwise.

| m | Largest budget | Number of maximizing scales | Second distinct budget |
|---|---:|---:|---:|
| odd m≥3 | 2^(m+1)−2^((m+1)/2)−2 | 1 | 2^m−2 |
| even m≥2 | 2^m−2 | m/2 | 2^m−2^(m/2)−2 |

In the odd case the runner-up occurs (m−1)/2 times; in the even case it occurs m/2 times. At m=1 the only scale is s=1 and Q=0. For example, the unique worst five-bit scale is 21, needing 54 reads, and the four-bit worst scales are 13 and 15, needing 14 each. In particular the central mark *does* help the worst odd-bit scale, but its unassisted support is so large that it still wins. This is an exact worst case for the two-value data, not a height statement for actual prime rows.

## The maximizing addresses

For odd m the only highest address is 3s=2^(m+1)−1, the (m+1)-bit all-ones word. It is divisible by 3 and gives the alternating scale s=(2^(m+1)−1)/3. Its popcount is (m+1)/2 with no adjacent ones. Every competing address has at most m ones, and the central discount cannot bridge the gap.

For every m≥2 the addresses with m ones fall into just two classes by the high bit of 3s:

- Below 2^(m+1), put 3s=2^(m+1)−1−2^j. The lower bound 3s≥3·2^(m−1) forces j≤m−2. When m is odd this is never divisible by 3; when m is even, exactly the even j work.
- At or above 2^(m+1), the two highest digits must be 10 (the upper endpoint is 3·2^m). Hence 3s=3·2^m−1−2^j with j≤m−1. Divisibility by 3 holds exactly for odd j.

The central discount can be read directly on these addresses. A scale has no adjacent ones iff all runs of ones in 3s have even length. Forward, 3s=s+2s is then a carry-free union of disjoint adjacent pairs. Conversely, chop all even runs into consecutive pairs and use the low bit of each pair to construct s, which is unique by division by 3. In the lower class both run lengths are even, while in the upper class the highest one is isolated. Thus upper-class addresses discharge no central discount; these are precisely the even-bit maximizers and the odd-bit runners-up. The lower class gives the even-bit runners-up: at m≥4 its 2^m−2^(m/2)−2 exceeds any budget with at most m−1 ones, and at m=2 both scales have already been listed.

For an (m+2)-bit address below 3·2^m, having m+1 ones would force the only missing bit to be at position m, giving 3·2^m−1, not divisible by three. At even m, the lower m+1-ones address 2^(m+1)−1 is also not divisible by three. This proves exhaustiveness. The physical mark distinction is the same reason the [fixed dyadic marks can miss unbounded integer height on a richer alphabet](https://github.com/eliottcassidy2000/math/blob/6005a7c5f7554593817ed5b000a420287e3343b8/research/gilbreath-atomic-height-unbounded-at-all-higher-dyadic-scales.md): support alone answers a query budget in the binary model, not unrestricted height.

## Replay

```javascript
const pop=x=>{let t=0;while(x){x&=x-1;t++;}return t;};
for(let m=2;m<=18;m++){
  const hist=new Map();
  for(let s=2**(m-1);s<2**m;s++){
    const q=2**pop(3*s)-2-((s&(s<<1))?0:2**pop(s));
    hist.set(q,(hist.get(q)||0)+1);
  }
  const got=[...hist].sort((a,b)=>b[0]-a[0]).slice(0,2);
  const expected=m%2
    ? [[2**(m+1)-2**((m+1)/2)-2,1],[2**m-2,(m-1)/2]]
    : [[2**m-2,m/2],[2**m-2**(m/2)-2,m/2]];
  if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(m);
}
```
