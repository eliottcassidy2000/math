# What the 6/12 prime wheel must leave to larger factors

The [13-gap endpoint wheel](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md) leaves five extremal words, and the [billion-prime census](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md) reaches eight gaps. Endpoint admissibility does not price the omitted sites. For a cutoff y, ask for the fewest omitted sites not divisible by any prime ≤y, over phases that preserve all endpoints. This is an exact, second wheel computation. In an actual consecutive-prime block each such site is composite and all its prime factors exceed y.

| Word after 4 | Span with initial 4 | y=13 |17|19|23|29|
|---|---:|---:|---:|---:|---:|---:|
|1121221112111|106|9|8|7|6|5|
|1121222121112|118|11|10|9|8|7|
|1212212211122|124|10|8|7|6|5|
|1221112111221|112|8|7|6|5|4|
|2211122122121|124|12|10|9|8|7|
|22111212 (actual record)|76|5|4|3|2|1|
|1212221 (first marked alias)|70|5|4|3|2|1|
|1222121 (second marked alias)|70|5|4|3|2|1|

For the observed record at 41,667,343, the actual holes surviving 29 are offsets 6,54,70, with least prime factors 193,89,347 respectively. For the two observed aliases at 16,949,059 and 126,218,857 the holes surviving 29 are respectively offsets (12,18,30,54,58) and (30,36,42,66). Even their counts (5 versus 4) differ although the wall and gap multiset coincide; the optimized wheel counts happen to be identical.

## Exact computation and its meaning

Use start n odd and n≡1 mod 3: the endpoints n and n+4 force this once n>3. Odd offsets are blocked by 2, and offsets 2 mod 3 by 3. For each remaining prime pick one offset class r=−n mod p outside the endpoint residues. It covers just the holes congruent to r, and CRT gives independence across primes. The minimum uncovered is therefore a maximum union with one choice per prime. This uses the marked residue interface in the [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): retain the covered set, not just each prime's count. The search below prunes solely by the sum of the largest additional cover per remaining prime, a valid overestimate even with overlap.

Every optimal phase can provision each leftover hole with a distinct reserved prime >span and >y. Such a prime hits no endpoint or other hole, and CRT gives a progression where all omitted sites are composite for sufficiently large starts. Conversely a prime >span can cover at most one uncovered hole, so the tabulated figure is exactly the minimum number of private primes in this particular two-tier scheme (primes ≤y or >span). This is not a lower bound on the number of *distinct* actual large factors: a middle-size prime can hit more than one hole. Under [Dickson's conjecture for admissible linear forms](https://dms.umontreal.ca/~andrew/PDF/Bulletin14.pdf), each constructed progression contains infinitely many starts with all designated endpoints prime. Indeed the progression primes fix no endpoint to zero, and at the other primes admissibility is inherited from the endpoint tuple. Without that conjecture the wheel counts are necessary constraints and CRT certificates for composite holes, not a consecutive-prime existence proof.

## Replay
```js
const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
const P=[5,7,11,13,17,19,23,29];
function pc(m){let n=0;for(;m;m&=m-1)n++;return n}
function profile(w){
  let E=[0,4];for(const a of w)E.push(E.at(-1)+6*Number(a));
  const H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
  const G=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>!E.some(x=>x%p===r))
            .map(r=>H.reduce((m,x,i)=>m|((x%p===r)?1<<i:0),0)));
  return [4,5,6,7,8].map(n=>{
    let best=-1;
    function go(i,m){
      if(i===n){best=Math.max(best,pc(m));return}
      let bd=pc(m);
      for(let j=i;j<n;j++)bd+=Math.max(...G[j].map(a=>pc(a&~m)));
      if(bd<=best)return;
      for(const a of G[i])go(i+1,m|a)
    }
    go(0,0);return H.length-best;
  });
}
const expected="9,8,7,6,5|11,10,9,8,7|10,8,7,6,5|8,7,6,5,4|12,10,9,8,7|5,4,3,2,1|5,4,3,2,1|5,4,3,2,1";
if(W.map(w=>profile(w).join()).join("|")!==expected)throw Error("hole budget");
```
