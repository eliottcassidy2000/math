# All 256 elementary rules: a fixed-seed center atlas

The [Rule 30 prizes](https://www.rule30prize.org/) ask about one fixed run, started by one black cell on a white line: eventual nonperiodicity, limiting half frequency, and a computational lower bound for the indexed center bit. This atlas studies that same initial condition and marked stationary center for all 256 elementary nearest-neighbor rules. In particular it is not an atlas of moving characteristics or arbitrary-seed trace languages. The comparison follows [the existing clock-versus-readout distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/0747860fae5dd8ed7c5f39b5a220b99cb6b04d73/concepts/exact-vs-noisy-traces/rule30-one-anchor-exact-xor-phase-price.md).

## Exact certificates

**152 one-sided boundary certificates.** For rule f write b_t for the orbit of the spatially constant zero background. The left side is blocked if, at each b in that orbit,
```
f(b,b,1−b) = f(b,b,b).
```
Then all sites to the left of the seed are forever background. At the center, once it also equals the background, its left input stays background and either right input gives the next background; the center can never become a defect again. Thus its defect bit is identically one or has a single one-to-zero change. Either way, the center trace is eventually periodic with period dividing two. The right-hand criterion is the reflected one. The quiescent background case gives 96 rules (one of two single truth-table bits must agree with zero). Each of the two nonquiescent cases gives 28: one of two disjoint pairs of bits must match its required values. This includes genuinely nonlinear rules with two-sided dependency, and does not require a period detector or time cutoff.

**All 16 affine rules.** Subtract the homogeneous background over F₂. The perturbation evolves by the linear Laurent multiplier A(X)=aX⁻¹+b+cX. The center at time t is the constant term of A(X)^t. Write the power as a product of A(X^(2^j)) over the binary digits of t. A term selecting any nonzero signed step cannot return to zero: the largest selected 2^j exceeds the sum of the smaller ones. So for t>0 the defect center is identically b. The homogeneous background solves its own scalar affine recurrence and has period dividing two once settled.

**Reflection-autonomous center.** If f is invariant under left/right exchange, the fixed-seed run stays symmetric. If f(a,b,a) is independent of a for each b, the center obeys a self-contained two-state map and is eventually periodic with period at most two. There are 16 such truth tables.

**Exact finite-state returns.** Store the finite background-relative support and the homogeneous background color. A repeated pair (support up to translation, background) is a certificate of infinite future recurrence with that drift. Zero drift yields a periodic center. Nonzero drift makes the whole translated pattern leave the center after finitely many repeats: all phases in one period are finite, so their drifting translates eventually avoid it. Empty support is separately final. This is a complete proof for each positive certificate rather than an inference from a finite central prefix.

## Census

Across times 0 through 256, 42 rules have vanishing defects, 32 show a standing return, and 96 show a drifting return. The positive certificates all already occur by time 11. Another 26 of the 86 without those returns are covered by one or more of the symbolic criteria, for **196 of 256 rules certified eventually periodic at the fixed center by these tests**. The residual list has 60 labels, or 40 classes under reflection, which fixes the marked center. Of course residual here means only *not decided by these tests*; it is not an assertion about the state of the literature for each rule. Reflection preserves the chosen seed; color complementation alone changes the background and is not used to merge the census.

Rule 30 is residual: the homogeneous background is zero, both fronts advance at speed one, and the defect width is exactly 2t+1. So a bounded-support shape return is ruled out, but this does not decide whether its center repeats. [Wolfram's prize announcement](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/) also explains Jen's separate two-adjacent-column result, which cannot be used as a one-column proof.

## Gilbreath coupling: the parity factor and the missing orientation

For integer absolute differencing (Δx)_i=|x_(i+1)−x_i|, its exact parity factor is f(a,b,c)=b XOR c, Rule 102 (reflection: Rule 60). Two differencing steps give the endpoints' XOR; in the centered coordinates this is Rule 90. Iterating carries the binomial coefficients modulo two, with the exact binary-submask stencil. The fact that these affine one-seed centers are elementary does **not** make the prime initial row Bernoulli or give a proof of Gilbreath.

For binary neighborhoods, an exact bridge to Rule 30 reads
```
f30(a,b,c) = (a XOR c) XOR 1_{b=1,c=0}.
```
Thus it keeps the shear of the doubled Gilbreath parity read, and adds **just the oriented 1→0 seam**, not the whole unoriented discrepancy mask. On a finite-support row the total output parity is the parity of the number of 1-runs, since the two outer contributions cancel globally. The orientation register is essential: e.g. the two length-three neighborhoods 010 and 101 have identical adjacent absolute differences, yet give 1 and 0 in Rule 30. This is a precise obstruction to transferring a proof based solely on the absolute adjacent-difference mask.

For integer inputs a=2u+e and b=2v+f, the next binary digit of |a−b| is u XOR v XOR I, where I is 1 exactly if the parities disagree and the odd endpoint is the smaller one. Pairing equal parity produces no carry; in the opposite-parity case, subtracting the odd unit from the even magnitude borrows precisely when the odd endpoint is smaller. This is the first extra named comparison beyond the Gilbreath parity trace.

## Reproduce

```js
const f=(r,a,b,c)=>r>>((a<<2)|(b<<1)|c)&1;
function blocked(r) {
 let all=new Set(),b=0;while(!all.has(b)){all.add(b);b=f(r,b,b,b);}
 return [["L",b=>f(r,b,b,b^1)],["R",b=>f(r,b^1,b,b)]].filter(([,g])=>[...all].every(b=>g(b)===f(r,b,b,b))).map(([s])=>s).join("");
}
function affine(r){let c=f(r,0,0,0),x=f(r,1,0,0)^c,y=f(r,0,1,0)^c,z=f(r,0,0,1)^c;for(let i=0;i<8;i++)if((r>>i&1)!==(c^(x*(i>>2))^(y*(i>>1&1))^(z*(i&1))))return false;return true;}
function mirror(r){for(let i=0;i<8;i++)if((r>>i&1)!==f(r,i&1,i>>1&1,i>>2))return false;return f(r,0,0,0)===f(r,1,0,1)&&f(r,0,1,0)===f(r,1,1,1);}
function run(r,T=256){let b=0,w=new Set([0]),seen=new Map(),min=0,max=0,vals=[];
 for(let t=0;t<=T;t++){vals.push(b^ +w.has(0));if(!w.size)return {kind:"vanished",t};
  const key=b+":"+[...w].map(x=>x-min).join(","); if(seen.has(key)){const [old,base]=seen.get(key);return {kind:min===base?"standing":"drifting",t,period:t-old,drift:min-base};}
  seen.set(key,[t,min]);const nb=f(r,b,b,b),nw=new Set();for(let x=min-1;x<=max+1;x++){if(f(r,b^ +w.has(x-1),b^ +w.has(x),b^ +w.has(x+1))!==nb)nw.add(x);} w=nw;b=nb; if(w.size){min=w.values().next().value;for(const x of w)max=x;}
 }
 return {kind:"unresolved",t:T,ones:vals.reduce((a,b)=>a+b)};
}
const A=Array.from({length:256},(_,r)=>({r,blocked:blocked(r),affine:affine(r),reflectionCenter:mirror(r),...run(r)}));

console.log(A);
```

### Balance among the certified periodic rules

The same certificates settle limiting frequency for those 196 rules: exactly **49** have limiting one-half density despite eventual periodicity, and **147** do not. For a standing return count one full center period. For a vanished, drifting, affine or blocked defect, balance is equivalent to alternating homogeneous background, since the defect is eventually constant. For a reflection-autonomous center use the two-state map g directly: balance is equivalent to g(0)=1 and g(1)=0. The overlapping certificates agree on every rule. In the replay, the standing-return balance test is twice the number of ones in vals[old..t−1] equal to t−old. This is a concrete separation of the first two prize questions in the surrounding rule family, not evidence for either answer on Rule 30.
