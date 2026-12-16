# Shift 30: exact targeted cover for the ten near-miss sites

The [first eleven-endpoint screen](https://github.com/eliottcassidy2000/math/blob/d9f493ffd772844508da59989bfe779d84e96d95/research/gilbreath-shift-thirty-partial-wheel-first-eleven-screen.md) records ten unmarked offsets passing probable primality at one near miss. Use them as named *targets for a fresh CRT progression*, not as an edit to the actual found start. Their half-offsets are 32,95,161,191,236,242,285,294,312,324. For a chosen prime p pick one half-offset class r avoiding all protected endpoint addresses, which imposes start ≡ −2r mod p. Cover all ten targets with the smallest bank.

**Exact:** with either 11 or 12 endpoints protected the first feasible largest prime is 29. The number of primes first falls to seven at cap 29 and six at 31. It reaches its global minimum five at **41** with 11 protected endpoints, but not until **73** with the twelfth also protected. Between these breakpoints the optimum remains constant.

```
11 endpoints: (p,r) = (5,1),(11,10),(17,5),(31,2),(41,37)
12 endpoints: (p,r) = (5,1),(17,5),(31,2),(43,27),(73,32)
```

These targeted constraints can be installed before filling a partial wheel; they do not say how many *other* interiors that wheel will cover. A newly chosen start must still have actual prime endpoints and every remaining interior must be shown composite. Distinct CRT residues can also compete on the same prime, so simply choosing the best divisor independently at each target would not certify this frontier. This targeted repair is complementary to the [whole-window frontier](https://github.com/eliottcassidy2000/math/blob/05f98d480f2c28cdb34375a9aa940a5d95e85e08/research/gilbreath-shift-thirty-common-start-cap73-pareto.md).

Proof by exact ten-bit dynamic programming: at each prime skip it or select one legal class, uniting its target mask with the prefix mask and charging one. For the global count floor it suffices to go through 293 (in fact this bound is not tight): every larger prime can hit at most one target, and 293 itself is larger than the difference span of 292 for the targets. To be rigorous about arbitrary many large singleton primes, finish the DP with ten independent cost-one singleton options. That relaxation permits all actual larger-prime contributions, so the resulting minimum of five remains a lower bound, attained by the printed banks.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335,365],
F=[32,95,161,191,236,242,285,294,312,324],P=[];
for(let p=3;p<=293;p+=2)if(P.every(q=>p%q))P.push(p);
for(const n of [11,12]){
 let D=Array(1024).fill(99);D[0]=0;let out=[];
 function step(O){const N=D.slice();for(let m of O)for(let z=0;z<1024;z++)
   N[z|m]=Math.min(N[z|m],D[z]+1);return N;}
 for(let p of P){
  const O=Array.from({length:p},(_,r)=>r).filter(r=>E.slice(0,n).every(x=>x%p!==r))
    .map(r=>F.reduce((s,x,i)=>s|((x%p===r?1:0)<<i),0));
  const N=step(O);if(N[1023]!==D[1023])out.push([p,N[1023]]);D=N;
 }
 if(JSON.stringify(out)!==JSON.stringify([[29,7],[31,6],[n===11?41:73,5]]))throw Error("frontier");
 for(let i=0;i<10;i++)D=step([1<<i]);
 if(D[1023]!==5)throw Error("global floor");
}
```
