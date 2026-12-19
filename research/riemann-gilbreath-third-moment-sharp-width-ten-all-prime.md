# Third-moment Gilbreath aliases attain width ten with all entries prime

The [Pascal parity barrier](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) gives width 10 as the first synthetic possibility with 2,3 and the endpoint fixed and gap moments 0 through 3 known. This width is attained by all-prime rows agreeing on the first **five actual primes**:

```
2, 3, 5, 7, 11, 59, 89,167,199,233   → apex 1
2, 3, 5, 7, 11, 61, 83,173,197,233   → apex 3
```

The four changed top sites carry `2,-6,6,-2`; the gap stencil on five sites is `2,-8,12,-8,2`, a fourth finite difference. Thus the gap moments through order three agree; starting the index at 0, they are (231,1324,8116,52180). Top parity agrees and propagates by XOR. The full comparison words (right minus left, = for a tie) are
```
+++++++++ / +=++-+-+ / -++-+-- / ++-+-+ / +--++ / --+- / -=- / -+ / -
```
The penultimate rows are (3,2) and (13,10). All entries are prime by trial division. Both rows skip primes; no consecutive-prime or prime-2-wall counterexample is claimed.

## Why width ten really is minimal

For a width n at most 9, let e_i=(B_i−A_i)/2. This is an integer sequence, zero at the first two sites and the endpoint. Gap moments through order 3 imply by summation by parts that the top changes annihilate powers through order 2. Reduce modulo two. For a fixed sign sheet the halved apex difference has Pascal coefficients from row n−1 modulo two. Rows up to 8, restricted to the available sites, give either a constant parity selector, a selector by index parity, or zero when n−1 is a power of two. The remaining patterns at n−1=5 and 6 can also be checked directly: after the first two sites and endpoint are removed, the constraints on the first four binomial-basis columns for the gap stencil, or the first three for top changes, eliminate their selector. Explicitly, top moment equality over the integers implies annihilation modulo two of `1,i,binom(i,2)`. For row 5 the interior support on available sites is {4}, represented there by `1+binom(i,2)`; for row 6 it is {2,4}, represented by the indicator of the even indices (the available indices are 2 through 5). For row 7 every coefficient is odd. Hence the halved difference is even at all smaller widths. At row 9 the only odd available position is 8, and the displayed fourth-difference gap stencil changes that top value by −2 exactly.

## Exact replay

```js
const A=[2,3,5,7,11,59,89,167,199,233],
      B=[2,3,5,7,11,61,83,173,197,233];
function verify(a){
 let r=a.slice(), signs=[],g=a.slice(1).map((x,i)=>x-a[i]);
 while(r.length>1){
   const d=r.slice(1).map((x,i)=>x-r[i]);
   signs.push(d.map(x=>x<0?"-":x?"+":"=").join(""));
   r=d.map(Math.abs);
 }
 for(const n of a)for(let i=2;i*i<=n;i++)if(n%i===0)throw Error("not prime");
 return {apex:r[0],signs:signs.join("/"),
   moments:[0,1,2,3].map(k=>g.reduce((s,x,i)=>s+x*i**k,0)).join(",")};
}
const l=verify(A),r=verify(B);
if(l.apex!==1||r.apex!==3||l.signs!==r.signs||l.moments!==r.moments||A.some((x,i)=>(x-B[i])%2))throw Error("mismatch");
```

The search matched every prefix sign before inverting the last edge. Each inverse fold `|u-r|=v` has candidates `r+v` and `r-v` when the second is nonnegative. This is an exact finite list of terminal candidates for either apex, independent of any prime heuristics. The [second-moment example](https://github.com/eliottcassidy2000/math/blob/9fccbaef15c694d647267af1f976ca0041818163/research/riemann-gilbreath-second-moment-prime-2-alias.md) gives the preceding rung; the [fixed last-coordinate test](https://github.com/eliottcassidy2000/math/blob/ea572a1fa954e2e4b054ada230c28089b432c8a7/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md) is the one-chamber predecessor to inverse folding; and the [Erdős moment stencil](https://github.com/eliottcassidy2000/math/blob/280ce44ff75c720d42b2a867493f6992caf863fb/research/riemann-erdos-abc-weight-five-conic-stencils.md) supplies a separate setting for exact moment cancellation.
