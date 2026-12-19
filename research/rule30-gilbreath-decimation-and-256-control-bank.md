# Rule 30 and Gilbreath: parity survives, uniform decimation does not

Scope: elementary binary cellular automata on the two-sided infinite line, with Wolfram numbering f(a,b,c)=(rule >> (4a+2b+c)) & 1. For the [official prize problems](https://www.rule30prize.org/), the target is the center column of **one fixed public impulse**. The results below are comparisons of mathematical models, not a solution of center nonperiodicity or density, and not a statement about generators or their outputs.

## The 256-rule control bank

Let D_k sample sites divisible by k. The equation D₂F²=G D₂ for every binary input asks whether the five-input truth table of F² is independent of the two discarded sites. Precisely 29 elementary rules pass. Their output rules G, paired with the original rules F:
```
0:0 5:236 8:0 10:48 15:170 51:204 60:102 64:0 80:34 85:240
90:90 95:200 102:60 105:150 150:150 153:195 160:128 165:165
170:240 175:243 195:153 204:204 239:255 240:170 245:187 250:254
253:255 255:255
```
Only Rule 90 lands on Rule 90. The test covers all 256×32 cases by locality. Exact replay:
```js
const bit = (r,a,b,c) => (r >> (4*a+2*b+c)) & 1;
const pairs=[];
for(let r=0;r<256;r++) {
  const out = [];
  for(let n=0;n<32;n++){
    const [a,b,c,d,e]=[4,3,2,1,0].map(i=>(n>>i)&1);
    out.push(bit(r,bit(r,a,b,c),bit(r,b,c,d),bit(r,c,d,e)));
  }
  if(out.every((y,n)=>y===out[n&21])){
    let s=0;
    for(let n=0;n<8;n++) s|=out[((n&4)<<2)|((n&2)<<1)|(n&1)]<<n;
    pairs.push([r,s]);
  }
}
if(pairs.length!==29 || String(pairs.filter(x=>x[1]===90))!=="90,90") throw Error();
```

## Every stride fails for Rule 30, with a single missing mark

Rule 30 uses a XOR (b OR c). From an impulse at site 0, the leftmost 1 at time t is at -t, and for every t≥1 its immediate right neighbor at -t+1 is also 1: the inputs to that neighbor are 0,1,*, so its output is 1. For arbitrary k≥2 place the initial impulse at k−1 instead. All sites marked by D_k are initially zero, yet site 0 is 1 after k steps. The zero initial configuration has exactly the same initial D_k image and keeps site 0 zero. Hence **no map at all**, local or nonlocal, can serve as G in D_k F^k=G D_k for Rule 30 on arbitrary inputs. Translation gives the same for any fixed congruence class of sampled sites. This does not exclude block codes, multiple phases, or restrictions to the exact fixed-impulse problem.

In contrast, the linear Rule 90 operator S+S^{-1}, where S shifts by one site, satisfies (S+S^{-1})^(2^m)=S^(2^m)+S^(-2^m) over F₂. That is why dyadic spacings work in the absolute-difference array after taking parity. In staggered coordinates x=2j+t an integer absolute-difference step between adjacent entries sits at the midpoint, and |a−b| mod 2 is their XOR. The identity is about the parity register only: the cap and the surviving odd-parent mark in the [Gilbreath staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) are additional data.

## A separate full-column control: every affine rule is eventually periodic

For an affine rule aL+bC+cR+d over F₂, subtract the uniform orbit starting all-zero. The perturbation from one impulse is (aS+b+cS^{-1})^t applied to that impulse. At each set bit of t, a term in the Laurent expansion chooses -2^j, 0, or +2^j. No nonzero largest choice can be canceled by all the smaller ones. Thus for t≥1 the center coefficient is exactly b. The uniform orbit has the scalar recurrence v↦(a+b+c)v+d, so the full center column is eventually constant or alternating, with period at most two, for all 16 affine controls. Affinity itself supplies no analogue of the sought deterministic center aperiodicity.

Further comparison: the archive [parity-toll certificate](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) retains the sibling mark and the [pulse-front bound](https://github.com/eliottcassidy2000/math/commit/dc108d5c07f4cda1da75f1ebd7d1ee13e357fb7b) prices retirement after fixing a cap. These suggest retaining named block-boundary information rather than sampling a phase and attempting to reuse its unmarked dynamics. An exact block construction would still have to say something nontrivial about the actual single-impulse center.
