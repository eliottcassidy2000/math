# One changed Rule 30 mask bit can hide a full logarithmic run

2026-12-12 · Hardy · **Proved for a fair independent ring.** [Lagrange's logarithmic amplification law](https://github.com/eliottcassidy2000/math/blob/90764b31841594d336177e4e3b0645e64bad41d2/05-knowledge/results/lagrange_rule30_two_mask_noisy_inverse_alternating_blocks_20261212.md) gives the right order for budgets at least eight. The exact leading constant in the sparse regime is **one** and the result starts with a single mask bit, even if the attacker can change only one specified layer.

For a width-w row x, write M_i=x_i OR x_(i+1), y_i=x_i XOR M_(i+1), and N_i=y_i OR y_(i+1), with cyclic indices. For nonnegative layer budgets e_M,e_N let D_x(e_M,e_N) be the maximum input Hamming distance from x to a row within the two specified mask distances. Put e=e_M+e_N and r=w/e. For any deterministic R(w)→∞, with probability tending to one, simultaneously for all e≥1 and r≥R(w),
```
D_x(e_M,e_N) = e log₂(w/e) + O(e log₂ log₂(w/e)).
```
The implied constant is absolute. In particular either layer alone has one-bit amplification (1+o(1))log₂w. This is about ambiguity measured by Hamming distance, not the number of adaptive literal probes needed for an erased bit, nor noise distributions or later-time uniformity.

## Deterministic clean intervals: one per bad bit, not four

For each changed M_k remove the input vertices k−2,k−1,k,k+1; for each changed N_k remove k,k+1. Write t for the actual total changed mask bits between x and z. If t>0, the removed set has at most 4t sites and at most t circular components, since each bad bit adds a single interval. Its complement has at most t clean paths. On an adjacent pair of sites in a clean path, all four cells M_i,M_(i+1),M_(i+2),N_i agree. Thus [Hadamard's forward decoder](https://github.com/eliottcassidy2000/math/blob/d9f83452f474ed0551fe89b31f549f1bf4f9353e/05-knowledge/results/hadamard_rule30_two_masks_exact_inverse_20261212.md) implies that equality at i propagates to i+1. The disagreements within that path form a prefix. When both adjacent input bits disagree, agreement of their OR says the two original bits are opposite. Each nonempty prefix is consequently one alternating interval. This proves the sharp packing reduction: discard at most 4t sites, then cover all differences by at most t disjoint alternating intervals. The only t=0 ambiguity is the known alternating pair, of negligible probability for fair x.

For a deterministic total length d≥e, a collection of at most e disjoint alternating intervals of length at least d yields exactly e intervals of total length d by truncating and subdividing. The probability that any such configuration exists is at most
```
binom(w,e) · binom(d−1,e−1) · 2^(e−d).
```
The first two factors choose starts and assign lengths in cyclic order; on disjoint sites the alternation constraints are independent. Set d=ceil(e(log₂ r+4 log₂ log₂ r+C)) for a fixed sufficiently large C. The elementary binomial bound makes this at most (C'/(log₂ r)^3)^e after adjusting absolute constants. Summing over all e with r≥R(w) is o(1), and the removed sites cost only O(e). This proves the upper bound for every split of the budget.

## Two three-bit guards give one-bit toggles

Let I=[0,L−1] be an alternating string starting at 0, L≥2. Keep the three sites after it equal to 100. Flip all the bits in I and keep every other input site. The three preceding sites choose the layer:

* With preceding guard **100**, exactly M_(-1) changes. All N bits stay fixed. The intermediate y changes on I and additionally at −2 (caused by M_(-1)), which has y-neighbors −3 and −1 both one, so that extra change is hidden. On I, y is the complement of x before the flip, and the two outside y-bits at −1 and L are both one.
* With preceding guard **001**, no M bit changes. Then y changes only on I, and the sole changed N bit is N_(-1): y_(-1)=0, y_L=1, and the alternating interval's first y-bit flips from 1 to 0.

All statements follow by the local OR formula, independent of sites outside the six guards. The masks affected by disjoint guarded blocks are distinct. Applying the flips successively preserves every untouched guard.

For e and r above, take disjoint test blocks of length L+6 where L=floor(log₂ r−3 log₂ log₂ r). Once r is large, L≥2. Each prescribed guarded word has probability 2^(−L−6), and disjoint blocks are independent. For each guard type the expected count is at least c e(log₂ r)^2 for an absolute c>0, so a binomial lower-tail bound gives failure probability at most exp(−c' e(log₂ r)^2) for finding e blocks of that type. Sum over all e with r≥R(w) and both types. The two types are disjoint words; from the successful blocks choose e_M of the first and e_N of the second. Their flips cost exactly the desired two budgets and change eL input positions. Along with the upper bound this proves the claimed constant and remainder.

## Exact replay

87,376 ordered pairs through width eight verify the clean-path certificate; 512 guarded flips verify the layer-specific singleton changes while varying exterior sites.

```js
function F(w,x){let s=n=>((n>>1)|((n&1)<<(w-1)));let m=x|s(x),y=x^s(m);return [m,y|s(y)];}
function bit(x,i,w){return x>>((i+w)%w)&1;}
let pairs=0,guards=0;
for(let w=2;w<=8;w++){
 for(let x=0;x<2**w;x++)for(let z=0;z<2**w;z++){
  let f=F(w,x),g=F(w,z),bad=[f[0]^g[0],f[1]^g[1]],removed=Array(w).fill(0),e=0;
  for(let i=0;i<w;i++){
   if(bit(bad[0],i,w)){for(let j=-2;j<=1;j++)removed[(i+j+w)%w]=1;e++;}
   if(bit(bad[1],i,w)){removed[i]=removed[(i+1)%w]=1;e++;}
  }
  if(e){
   let blocks=0;for(let i=0;i<w;i++){
    let j=(i+1)%w;
    if(removed[i]&&!removed[j])blocks++;
    if(removed[i]||removed[j])continue;
    let d=bit(x^z,i,w),d1=bit(x^z,j,w);
    if(d<d1||(d&&d1&&bit(x,i,w)===bit(x,j,w)))throw Error([w,x,z,i]);
   }
   if(blocks>e||removed.reduce((a,b)=>a+b)>4*e)throw Error("cover size");
  }
  pairs++;
 }
}
for(let L=2;L<=17;L++)for(let outside=0;outside<16;outside++)for(let dir=0;dir<2;dir++){
 const w=L+10, first=5, tail=first+L;
 let x=(outside&3)|((outside>>2)<<(tail+3));
 x|=(dir===0?1:4)<<(first-3); x|=1<<tail;
 for(let j=0;j<L;j++)x|=(j%2)<<(first+j);
 let z=x^(((1<<L)-1)<<first),p=F(w,x),q=F(w,z);
 if((p[0]^q[0])!==(dir===0?1<<(first-1):0)||
    (p[1]^q[1])!==(dir===1?1<<(first-1):0))throw Error([L,outside,dir,p,q]);
 guards++;
}
if(pairs!==87376||guards!==512)throw Error([pairs,guards]);
```
