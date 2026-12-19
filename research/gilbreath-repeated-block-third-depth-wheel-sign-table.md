# The third coarse depth on the p=L+3 repeated-block wheel

The [endpoint-ratio wheel](https://github.com/eliottcassidy2000/math/blob/844d112c429d62e243798f58bc8c124a84cff64b/research/gilbreath-repeated-prime-blocks-endpoint-ratio-wheel.md) and [depth-two sign gate](https://github.com/eliottcassidy2000/math/blob/965695ce480d3220a94063133e3c42d3fd15e026/research/hardy-gilbreath-repeated-block-wheel-second-depth-sign-gate.md) give a depth-three test with new nonalternating routes.

Let p=L+3 be prime, p≥11. Let a,b,c,d be four consecutive coarse positive increments, each repeated L times on an everywhere nonzero mod p tape, with none of those increments zero mod p. Let F=−2 and B=−1/2 denote the endpoint ratios. Write (x,y,z)=(|b−a|,|c−b|,|d−c|) for the first difference row. Let E mean that y is not strictly between x and z; otherwise use M. In case E the third absolute difference is |x−z|, and in case M it is |x+z−2y|. A tie can be assigned to E.

Except at p=11,17,23, the complete divisibility gate at depth three is:

- E: the ratio word is BBFF, FFBB, BFBF, or FBFB, and the first and last signs of the unscaled increments b−a,c−b,d−c are equal.
- M: the word is BFBF, FBFB, FBBF, or BFFB, and the original signs are +−+ or −+−.

For the exceptions, normalize the first sign to + by reversing all signs in the residue test, which does not change divisibility. The additional signatures are:
- p=11: E for FFFB or FBBB, first and last signs opposite.
- p=17: M for FFFB with +−−, or FBBB with ++−.
- p=23: M for either FFFB or FBBB with +++.

These tests are on given legal inputs, not on a stochastic assignment of signs. In particular for the dyadic L=16 wheel (p=19), the coarse tape (8,11,4,34) is legal with starting residue 8 and ratios FBBF. Its difference rows are (3,7,30), (4,23), and (19). Neither second-row output is divisible by 19, but the third-row output is positive and divisible by 19. Thus depth three can return to zero mod p without propagating a depth-two zero. Dyadic replication transfers this integer example to fine depth 48, with no assertion of consecutive-prime realization.

## Exact finite criterion and proof

Normalize the first residue a to 8. Adjacent gap ratios for FF, FB, BF, BB are respectively −2, −1, −1, −1/2, so recursively compute normalized integer heights h₀=8, h₁,h₂,h₃ using these factors. Set v_i=h_(i+1)−h_i. For input signs s_i, replace x,y,z in the appropriate zero test by s_i v_i. All denominators were cleared by the factor 8, which is a unit at p≥11. Enumerating the sixteen words and four sign choices with s₀=1 gives the table. The only prime divisors ≥11 of nonzero entries are 11,17,23. One direct replay is:

~~~js
let exact=[], extra={};
for(let u=0;u<16;u++){
  const w=Array.from({length:4},(_,j)=>(u>>j&1)?"B":"F").join("");
  let h=[8];
  for(let j=0;j<3;j++)h.push(h[j]*(w[j]!==w[j+1]?-1:w[j]==="F"?-2:-.5));
  let v=h.slice(1).map((a,j)=>a-h[j]);
  for(let s of [[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]]){
    const [x,y,z]=v.map((a,j)=>a*s[j]);
    for(let [tag,k] of [["E",x-z],["M",x+z-2*y]]){
      if(k===0)exact.push([w,tag,s]);
      else for(let p=11;p<=Math.abs(k);p++)if(k%p===0){
        let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
        if(prime)(extra[p]??=[]).push([w,tag,s]);
      }
    }
  }
}
~~~

The wheel is still a necessary residue constraint rather than a source of actual primes. The new condition is that comparison signs select different zero tests at different depths.
