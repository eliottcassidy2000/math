# A macroscopic carry casts a whole geometric shadow

Extend [the adjacent half-shadow calculation](https://github.com/eliottcassidy2000/math/blob/826ef7a872790c1675990e389fdfe8a84c1f8488/research/erdos-chord-palindrome-adjacent-gap-mixed-moments-half-shadow.md) to an entire ordered side. A pivot goes from P 0 1^a 0^b to P 1 0^(b+1) 1^(a−1). Let g be its positive gap, z>0 the integer obtained by stripping the leading 1 from P, ℓ=max(a−1,b), and s=min(a−1,b). Assume ℓ>s. Look left of g when b dominates, right when a−1 dominates. If g_j is the j-th neighboring gap on that side, then uniformly for 1≤j≤ℓ,
```
2^j g_j/g = 1 - 4^(-(ℓ-j+1)) + O(2^(-(ℓ-s)) + 1/z).
```
The constant is absolute. In particular the final gap before leaving this deterministic shadow is asymptotic to **three fourths** of its naive geometric extrapolation, not the full extrapolation.

### Proof

In the long-zeros case the successive predecessors move the rightmost one one place to the right, up to the word ending with that one. The j-th adjacent pivot has type (1,b−j). Its unchanged prefix has length |P|+a+j−1 and extends P. In the long-ones case the successive successors move the first zero of the final one-run one place to the right until it is at the very end. The j-th pivot has type (a−j,0); its unchanged prefix extends P by b+j bits. These elementary moves follow directly from fixed-weight lexicographic predecessor/successor, preserve balance, and give a valid pivot even at j=ℓ.

In both cases the neighboring slope from [the exact affine formula](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md) is 8·4^(ℓ−j)−2. On the long-zeros side the leading central slope is 2^(a+2)4^b, and on the long-ones side it is 2^(b+3)4^(a−1); in both cases its relative error from dropping the other terms is O(2^(-(ℓ−s))). The extended prefix replaces z by 2^d z + O(2^d), with the precise d above. The affine constants and last-bit term contribute relative O(1/z) uniformly: at P=10 the sum of the elementary positive increments is bounded by (2^a+2^b)(6·2^(a+b)+4), which is O(K(a,b)), including a=1,b=0. The neighboring prefix value is at least z. Multiplying the ratio of leading slopes by 2^(d+j) gives exactly 1−4^(-(ℓ−j+1)); the bounds are uniform through the final neighbor.

### Moment-biased consequence

Sample pivots with probability proportional to g^q, q>1. The [negative-binomial saddle](https://github.com/eliottcassidy2000/math/blob/bf5a25aae6c1d7d855510e7afea97f4a33d4706c/research/cauchy-chord-palindrome-supercritical-moment-exact-prefactor.md) has x=2^q and yields ℓ/m→(x−2)/(x−1); s is tight and the stripped prefix has both length and number of ones proportional to m in probability. Thus z→∞ and the displayed error tends to zero in probability, uniformly to the terminal rule. On any shorter interval j≤((x−2)/(x−1)−ε)m, the rescaled side is uniformly asymptotic to a pure dyadic geometric sequence. For q=2, this gives a shadow of approximate length 2m/3, with the explicit boundary correction at its end. Nothing is asserted about the unselected side after a fresh carry, or about Chan–Pak attainment.

### Exact integer checks on two balanced words

```js

function H(s){let h=0n,x=0n,p=0n;for(const c of s+[...s].reverse().join('')){let a=BigInt(c);if(!a)h+=x+p;x=2n*x+a;p=a;}return h;}
function forward(w){const t=/01+0*$/.exec(w);if(!t)return;const p=t.index,o=t[0].split('1').length-1,b=t[0].length-o-1;if(p===0)return;return w.slice(0,p)+'1'+'0'.repeat(b+1)+'1'.repeat(o-1);}
function backward(w){const t=/10+1*$/.exec(w);if(!t)return;const p=t.index,b=t[0].split('0').length-2,a=t[0].length-b-1;if(p===0)return;return w.slice(0,p)+'0'+'1'.repeat(a)+'0'.repeat(b);}
function verify(P,a,b,direction){
  let w=P+'0'+'1'.repeat(a)+'0'.repeat(b),v=forward(w),start=H(w)-H(v);
  if(2*[...w].filter(x=>x==='1').length!==w.length)throw Error('balance');
  const L=direction==='left'?b:a-1;
  for(let j=1;j<=L;j++){
    let g;
    if(direction==='left'){const u=backward(w);g=H(u)-H(w);w=u;}
    else{const u=forward(v);g=H(v)-H(u);v=u;}
    const k=BigInt(L-j+1), den=4n**k, error=(2n**BigInt(j)*g*den)-(den-1n)*start;
    if((error<0n?-error:error)*100000000n>start*den)throw Error('shadow '+j);
  }
}
verify('1101001'.repeat(20)+'1'.repeat(43),3,65,'left');
verify('1011010'.repeat(20)+'0'.repeat(83),68,4,'right');

```
