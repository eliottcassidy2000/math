# Two prices improve the ordinary Collatz square-mark bound

Extend the [311/20 ordinary-move certificate](https://github.com/eliottcassidy2000/math/commit/ab2be9267125d310f344f0e83d140435127c55a8) by **not combining odd moves and halvings before building the potential**. On an ordinary positive primitive cycle with k odd steps, h halvings and m square-sum marks,

    13k + 14h ≥ 212m.

On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), h/k ≤ 6815479227973696/4300088629776831, so the marked fraction is **below 16.599%**. This improves the bound from 311/20 without a new modulus. No optimum for these prices or for this graph is asserted.

## Reuse the exact marked overgraph

Use the [published mod-5/11/23 compiler and exhaustive wildcard patch](https://github.com/eliottcassidy2000/math/commit/9eb7296260b47b990cbb74df9378a2763888059a), based on [the original compiler](https://github.com/eliottcassidy2000/math/commit/2d941a12d8b6053c09564b89e70d3bedc27f3f2a), with reset K=24 and keep the odd count g when pushing a cheap edge: replace both push calls `E.push([ids(a,x),...,n])` by `E.push([ids(a,x),...,n,g])`, where n is the ordinary cost and the ellipsis is its unchanged destination. The graph has 10,121 states and 170,415 cheap edges (with multiplicity). No cheap transition was removed to fit the new objective.

For a cheap singleton of cost n, the allowed potential increment is 13g+14(n−g)−212. The high-cost fallback must be charged differently from an unweighted reset: if n≥24, the current marked exponent is even ≥2, so h≥g+1 and h≥ceil((n+1)/2), giving weight at least 13·24+13=325, slack 113. For the deferred pair (the old 12-gap and its successor), its odd count is at least eight and halvings at least 31, giving weight at least 13·8+14·31=538, slack 114 for two marks. Use the same disjoint pairing as before.

## Exact potential

    const G=graph(24,[5,11,23]), {E,N}=G;
    if(N!==10121||E.length!==170415)throw Error("graph");
    const d=new Int32Array(N);
    let settled=false;
    for(let t=0;t<100;t++){
      let changed=false;
      for(const [i,j,n,g] of E){
        const bound=d[i]+13*g+14*(n-g)-212;
        if(bound<d[j]){d[j]=bound;changed=true;}
      }
      if(!changed){settled=true;break;}
    }
    if(!settled)throw Error("relaxation");
    let lo=0,hi=0,lo2=0;
    for(let i=0;i<N;i++){
      lo=Math.min(lo,d[i]);hi=Math.max(hi,d[i]);
      if(i<1265)lo2=Math.min(lo2,d[i]);
    }
    if(lo!==-113||hi!==0||lo2!==-51)throw Error("range");
    for(const [i,j,n,g] of E)
      if(d[j]-d[i]>13*g+14*(n-g)-212)throw Error("cheap");
    if(hi-lo>113||hi-lo2>114)throw Error("expensive or deferred");

The expensive and deferred checks also hold with the global span for both (113≤114); the stronger named exponent-2 range is retained for future refinements. All potential differences cancel when summed on a cyclic trace. The affine weights are checked on the actual (g,n−g) pair: optimizing over one ordinary-cost aggregate first would erase the global information about h/k supplied by the return equation. This is the same reason the [integral square-sum clock](https://github.com/eliottcassidy2000/math/commit/e2ee47edbbb33ae3dc9b11039c2fa3e0d8723194) retained two marked port contributions instead of matching one determinant alone.
