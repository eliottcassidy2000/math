# Source-priced resets put Collatz square marks below 16.278 percent

The [two-price certificate](https://github.com/eliottcassidy2000/math/commit/663eb4b8a3546949272e0067e1dfaaf0aabce2ec) paid the same fallback cost for every expensive source. Yet the deepest cheap-potential minimum occurs at the wildcard, which means the next marked exponent is already large. Preserve that implication all the way through the reset. On the same exact mod-(5·11·23) graph and the same cycle hypotheses, this gives

    45k + 55h ≥ 812m.

Using [Banthia's stated ratio inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), the marked fraction is less than 16.278%. Neither real cycles nor candidate periods are excluded by the density bound alone.

## Charge the actual source class

Use the reset-24 graph of the two-price paper, with g retained and the uniform high-exponent representatives. Each exact source class A=2,4,...,16 retains its exponent. The wildcard guarantees its real exponent is at least A=18. For a fallback gap with g odd steps and u halvings, we know

    g≥4,  g+u≥24,  u≥A+g-1.

So charge the exact lower bound on 45g+55u subject only to those constraints. For A=2,4,...,16 the minimum occurs at g=(24−A)/2, u=24−g: below that g the objective is decreasing; above it, u stops decreasing and the objective increases. For wildcard A=18, the best feasible pair is (4,21). Subtracting 812, the fallback allowances are

    (398,408,418,428,438,448,458,468,523).

The deferred 12-plus-successor redirection still has at least eight odd steps and 31 halvings. Its allowance for two marks is 45·8+55·31−2·812=441 and its source is in the exponent-2 class.

## Independent finite potential check

The cheap graph remains exactly the one in the two-price note. Starting at zero, relax against 45g+55(n−g)−812 as in that note; the graph settles on the sixth pass. The class minima are

    (-260,-369,-232,-276,-252,-248,-134,-231,-516),

and the global maximum is zero. Thus every costly edge, whose target may be unknown, satisfies the bound from its true source class. The same check applies to the redirection from class 2. Verify in JavaScript after constructing the graph G and relaxation d:

    const caps=[398,408,418,428,438,448,458,468,523];
    if(G.N!==10121||G.E.length!==170415)throw Error("graph");
    for(const [i,j,n,g] of G.E)
      if(d[j]-d[i]>45*g+55*(n-g)-812)throw Error("cheap");
    for(let i=0;i<G.N;i++){
      const c=Math.floor(i/1265);
      if(d[i]>0||-d[i]>caps[c]||(c===0&&-d[i]>441))throw Error("source");
    }

Summing around the full marked cycle cancels the potential. The conversion is exact: (45+55·6815479227973696/4300088629776831)/812 < .16278. The structural change is not a new sieve: an unknown *large* label and a wholly unknown label have different future costs. This combines the older [reset-bank potential](https://github.com/eliottcassidy2000/math/commit/ab2be9267125d310f344f0e83d140435127c55a8) with [keeping the mark at a late seam](https://github.com/eliottcassidy2000/math/commit/651440acfe32f4933195774c92c9e1b22ca7cdf3) and the [separate odd/halving weights](https://github.com/eliottcassidy2000/math/commit/663eb4b8a3546949272e0067e1dfaaf0aabce2ec).
