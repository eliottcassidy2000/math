# Quartic Gilbreath boards have exact forcing threshold fourteen

For a strictly increasing run of 14 values of a real polynomial of degree at most 4 on successive integers, some consecutive six values have a zero or repeated entry in the absolute-difference board starting with their five gaps. The bound is exact **even when all six-subsets are allowed**: the following 13 increasing quartic values pass all 1,716 boards.
```
0 3835 6956 9749 12506 15425 18610 22071 25724 29391 32800 35585 37286
```
Compared with the [cubic sign-safe result](https://github.com/eliottcassidy2000/math/blob/557a8e98f0fe2399c628ad7e8741cf4c415a544c/research/nemenyi-gilbreath-polynomial-digit-host-density-barrier.md), both the quadratic and the linear comparison rows now matter. A simple count of spoiled windows gives the sharp bound without searching polynomial coefficients.

## Count roots by the windows they spoil

For degree at most d, use windows of d+2 points. At signed order r, a window reads d+2−r consecutive values of Δ^r f. Start with the positive first row. Keep a window if every retained signed row has a common nonzero sign, so the corresponding absolute-difference rows are exactly the magnitudes of the signed rows.

At stage r=2,…,d−1, a zero in any still-retained window already proves the desired conclusion. This also covers an identically zero polynomial at that order. If there are no such zeros, the only way to discard a window is a strict sign change across some pair of consecutive integer indices. Every such sign change needs a root between the indices, and Δ^r f has at most d−r roots. Each pair straddling a root lies in at most d+1−r windows; indexing the left endpoint of the pair inside the row gives exactly that many possible starts before clipping at the outer boundaries. Thus at most (d+1−r)(d−r) windows are spoiled at stage r. This argument does not charge an integer root as an extra lost window: either a retained window sees the zero, or it was excluded already.

If one window survives, its last row, of size two, is |Δ^d f|, necessarily constant. So length
```
L_d = d+2 + Σ_(r=2)^(d−1) (d+1−r)(d−r)
    = d+2 + (d−2)(d−1)d/3
```
suffices for every d≥2. For d=4 there are nine windows at length 14, of which the two second-row roots spoil at most six, and the single third-row root at most two. The same bound gives exact lengths four and seven in degrees two and three. It is an upper bound only for degrees greater than four.

## Exact sharpness replay

The displayed witness starts with (0,3835) and has second signed difference −47i²+433i−714 at index i (zero-based). Its fourth signed difference is constant −94. The quadratic changes sign between indices 2/3 and 7/8, and its first difference changes sign between 4/5. The three discarded blocks of starting positions are exactly {0,1,2}, {5,6,7}, and {3,4}. Thus it attains the counting obstruction at length 13. The replay below verifies *all* subsets rather than only the consecutive windows:
```js
const y=[0,3835];
for(let i=0;i<11;i++)y.push(2*y.at(-1)-y.at(-2)-47*i*i+433*i-714);
let checked=0,min=Infinity;
function visit(a,j){
  if(a.length===6){
    let q=a.slice(1).map((x,i)=>x-a[i]), v=[...q];
    while(q.length>1){
      q=q.slice(1).map((x,i)=>Math.abs(x-q[i]));v.push(...q);
    }
    if(v.includes(0)||new Set(v).size!==15)throw Error("bad board");
    checked++;min=Math.min(min,...v);
    return;
  }
  for(let k=j;k<=y.length-6+a.length;k++)visit([...a,y[k]],k+1);
}
visit([],0);
if(checked!==1716||min!==1)throw Error("replay count");
```
Multiplying the marks by six makes them prime-tuple admissible: before scaling the only covered primes among 2,3,5,7,11,13 are 2 and 3; larger primes cannot be covered by 13 marks. This is not an actual consecutive-prime claim. As a density consequence for arbitrary monotone degree-four residue-digit charts with J lower digits, monochromatic length 14 yields collision after the carry lift, hence the bound 16^J r₁₄(N). The [ordinary power-digit chart](https://github.com/eliottcassidy2000/math/blob/8618343b5ced6ef5e998739667bfe0b06e7c84b7/research/weil-gilbreath-moment-chart-density-barrier-all-depths.md) has a stronger bound because its leading surviving digit fixes signs, which does not hold for general quartic sequences. Neither bound addresses Gilbreath's leading ones.
