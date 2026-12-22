# The eight-mark fourth-order filter has a ten-bit-fiber six-clock

2026-12-22. Extends [our fourth-order Prouhet denominator filter](https://github.com/eliottcassidy2000/math/commit/5467df757f9806e6dea34f9c9f7470769a31eeab), [Shannon's exact alternating binary transport](https://github.com/eliottcassidy2000/math/commit/34f0b92ba841da28c249fc482684b827caa8322c) and Hardy's first-bit anchor for the one-difference clock. Here we retain the exact admissible signed output of the fourth-order filter, not the nine-symbol envelope.

Write P(T)=(1-T)^4(1+T)(1+T+T^2), coefficient list (1,-2,0,1,1,0,-2,1). For a binary lane b indexed by consecutive steps, the output is (P(T)b)_i=sum c_j b_(i+j). Its alphabet is [-4,4]. For the decimal stride h, there are h independent lanes. The signed decimal representation is unique: a first differing signed digit dominates the total possible later difference because 8/9<1.

## 1. The precise finite kernel cutoff is seventeen input sites

If two length-N binary words have the same output (length N-7), their difference d lies in {-1,0,1} and solves P(T)d=0 throughout the available stencil windows. For N>=17, every such d is six-periodic on the whole input and satisfies
    d_0-d_3 = d_4-d_1 = d_2-d_5.
The converse is immediate from P's factors. Indeed any six-periodic sequence decomposes into frequencies of orders 1,2,3,6; the displayed constraints are exactly absence of the two primitive sixth frequencies, equivalently d modulo 6 is additive on the 2-by-3 grid with coordinates parity and residue mod 3. The first seven entries determine the entire recurrence. An exact 3^7=2187-state check below establishes the sharp finite boundary: 45 initial septuples already satisfy this six-clock, and every other septuple exits [-1,1] by length 17. The maximum length of a non-six-clock solution is sixteen, attained e.g. by (-1,-1,-1,-1,0,-1,0,0,0,0,1,0,1,1,1,1). Each such ternary difference is realizable as a binary-pair difference by taking its positive and negative parts. Thus the threshold concerns real binary words too.

There is an independent (weaker cutoff) purely analytic proof: P divides (T^6-1)^4. In each residue lane mod 6 the difference must therefore be a degree-at-most-three polynomial. If N>=60 each lane has at least ten values, all in {-1,0,1}, so a nonconstant polynomial is impossible by the root count for its three level equations. Hence the bounded infinite kernel has the same six-clock.

## 2. Exact number of attainable output words

For N>=17 let n_r be the number of input sites congruent to r mod 6, and let the three pairs (e_j,o_j) be (0,3),(4,1),(2,5), the two parity positions of each residue mod 3. Then the exact number of distinct attainable output words is

    C_N = product_j (2^(n_ej+n_oj)-1)
          - product_j (2^n_ej+2^n_oj-2).

Proof: two input words agreeing on outputs can differ only in those residue lanes which are constant throughout. All nonconstant lanes are exactly preserved, including their full binary word. Fix S, the set of lanes constant; the number of ways to fill all nonconstant lanes is product_(r notin S)(2^n_r-2). For each pair j let s_j be the number of its lanes in S. The difference of its two constant lane bits (fixed nonconstant lanes omitted) has an interval of s_j+1 possible integer values. Two assignments give the same output iff their three pair differences change by one common additive constant. Translate each triple downward as far as possible within its product of intervals; the representative is unique and touches at least one lower endpoint. Hence the number of distinct constant choices is product_j(s_j+1)-product_j s_j. This condition includes the zero choice of unobserved sides, and is independent of the actual preserved nonconstant words.

Sum over all S. On pair with complement weights u=2^n_e-2,v=2^n_o-2, the first sum is uv+2u+2v+3=(u+2)(v+2)-1; the second is u+v+2. Factoring the three independent sums proves the formula.

For m=N-7=1..13, exact counts by binary-word enumeration are
    9, 69, 365, 1221, 2955, 6459, 13679, 28679, 59079,
    121079, 247303, 499751, 1009351.
The closed formula first holds at m=10, and it holds at all larger m by the kernel proof. For h lanes, a length-L signed output has lengths m_j=floor((L+h-1-j)/h), j=0..h-1. Multiply the corresponding lane counts (zero-length lanes contribute 1). Thus one can use actual output counts in the cylinder cover instead of 9^L. For fixed h the growth exponent is log_10 2, with prefactor at most 2^(7h); this does not improve the previous growing-h asymptotic automatically, because at short length relative to h most lanes have only one output.

## 3. Sharp fiber sizes and the exact periodic kernel

On six entirely constant residue lanes we have 64 binary assignments and 19 distinct primitive-frequency registers. Their exact sizes are:
    6 fibers of size 1, 6 of size 2, 6 of size 6, 1 of size 10.
These follow by counting triples of differences in {-1,0,1}^3 up to common translation, where a zero difference has two binary realizations. The all-zero register has size 10: the shifts +/-1 each give one assignment and shift zero gives eight. Restricting arbitrary lanes to fixed nonconstant words cannot enlarge a fiber, so 10 is a sharp bound on the number of binary preimages for each lane, for all N>=17 and on infinite lanes. Across h independent lanes the sharp cap is 10^h.

In particular the binary zero-output configurations are exactly those of period dividing 2 or 3 (not every 6-periodic binary sequence). Indeed additivity on the 2-by-3 grid means that if two rows differ they differ by a nonzero constant; because entries are binary, both rows must be constant, giving period 2. Otherwise the rows coincide, giving period 3. There are 4+8-2=10 such configurations.

For global period dividing T and stride h, put g=gcd(h,T), d=T/g. The shift by h has g cycles of length d, and each cycle independently carries a binary kernel word of period dividing 2 or 3. Hence the exact count is
    [2^gcd(2,d)+2^gcd(3,d)-2]^g.
Möbius inversion in T gives the least-period counts. This formula checks actual marked cycles, not just the union of period-two and period-three configurations across the whole board.

## 4. Finite exact replay of the sharp threshold

```js
const c=[1,-2,0,1,1,0,-2,1];
let max=0,periodic=0;
for(let code=0;code<3**7;code++){
  let v=code,d=[];
  for(let j=0;j<7;j++){d.push(v%3-1);v=Math.floor(v/3)}
  if(d[6]===d[0]&&d[0]-d[3]===d[4]-d[1]&&d[0]-d[3]===d[2]-d[5]){
    periodic++;continue;
  }
  while(d.length<17){
    let a=0,i=d.length-7;
    for(let j=0;j<7;j++)a-=c[j]*d[i+j];
    if(Math.abs(a)>1)break;
    d.push(a);
  }
  max=Math.max(max,d.length);
}
if(max!==16||periodic!==45)throw Error("cutoff");
```

Independent exhaustive binary-word replay through N=20 confirms each displayed count. The exact six-clock and formula therefore replace the naive nine-symbol cover after ten outputs per lane. A rational membership decoder can exploit the sharp kernel by preserving the named initial bits, instead of treating all balanced signed tapes as admissible. This is a stronger local digit model, not a claim about the digit distribution of pi.

## Fresh archive roots

* [Rational three-cycle and period-six audits](https://github.com/eliottcassidy2000/math/commit/10b1ae0ea9d9ebdcbff2d1e7bcf07e2526c432f7): explicit SL2 order-six lift and hostile modular control motivate retaining the distinction between a six-clock and its independent two/three components.
* [August Rule30 cyclotomic kernel character obstruction](https://github.com/eliottcassidy2000/math/commit/956fc5d0e17f9d8d3eed5b473f3b7f5c3d1d7c64): a hidden cyclotomic component is precisely a kernel character, not just a period address; ours keeps the primitive sixth character.
* [March ladder/Morgan-Voyce, transfer-matrix and cyclotomic synthesis](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562): its period-six polynomial evaluation and integer coding viewpoint correspond here to retaining the 2x3 difference grid.
