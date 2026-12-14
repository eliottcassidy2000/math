# Eighth-grid saturation by 43/2 for sheets 2,3,5,7

Every normalized cost on the eighth-grid at or above **43/2** occurs in the bank {2,3,5,7}. This improves the [earlier construction starting at 421+3/4](https://github.com/eliottcassidy2000/math/blob/cc749b739ac87665abc662b447cde14f5c05f82b/research/mixed_prime_cycle_trade_eventual_dyadic_saturation_20261214.md). It is an upper bound on the true saturation cutoff, not a claim that the preceding grid point is absent.

## A runway of 88 eighths, then copy it

Use only two prime-free addresses, 1 and 11. A degree-n integer checkerboard at address 11 adds 11n in normalized units and cannot interact with address 1. So it suffices to realize 88 consecutive eighth-numerators at address 1. If these numerators start at L, for any target N≥L use its unique representative d∈[L,L+87] modulo 88, and put a checkerboard of amplitude (N−d)/88 at address 11.

The interval [172,259] is realized by a small signed-star library, with each one-sheet shift coefficient in {−3p,…,3p} in steps of p, and integer center in [−25,25]. No case relies on cancellation between the two addresses. This is an exact finite construction of the interval, not a search over all discrepancies.

For an array with shift weights w_i in p_iZ, on each of the 16 binary sites let u be the sum of active signed shifts, a the largest active positive weight (or zero), and b the largest magnitude of an active negative weight (or zero). The site cost is max(c+u+2b,−c−u+2a). Every site outside the central cube sees at most one shifted checkerboard, and each shift has eight such sites, all contributing its absolute weight. Divide the sum by 16 for the normalized cost. This is the [signed singleton-star formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md), with the allowed integral multiples made explicit. Divisibility and line balancing are maintained termwise, even for a zero shift. An even raw sum gives an integer eighth-numerator.

The replay returns an explicit signed center and weight vector for every numerator in the interval. The least address-1 star in this particular search is not used as a certificate of absence for any omitted point. For any larger eighth-numerator, the periodic filler provides the rest of the certificate.

```js
const P=[2,3,5,7], table=new Map();
function price(c,W) {
  let raw=8*W.reduce((sum,w)=>sum+Math.abs(w),0);
  for(let bits=0;bits<16;bits++){
    let a=0,b=0,u=0;
    for(let i=0;i<4;i++)if((bits>>i)&1){
      const w=W[i];u+=w;a=Math.max(a,w);b=Math.max(b,-w);
    }
    raw+=Math.max(c+u+2*b,-c-u+2*a);
  }
  if(raw%2) throw Error("odd raw bill");
  const d=raw/2;
  if(d>=172&&d<=259&&!table.has(d))table.set(d,[c,W.slice()]);
}
function walk(W){
  if(W.length===4){
    for(let c=-25;c<=25;c++)price(c,W);
    return;
  }
  for(let j=-3;j<=3;j++)walk([...W,j*P[W.length]]);
}
walk([]);
for(let d=172;d<=259;d++)if(!table.has(d))throw Error("gap at "+d);
function witness(N){
  if(!Number.isInteger(N)||N<172)throw Error("target outside certified range");
  const d=172+(N-172)%88;
  return {starAtOne:table.get(d),checkerboardAmplitudeAtEleven:(N-d)/88};
}
console.log(table.size,witness(172),witness(260));
```

The mechanism is a [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger): reserve an unused address and reduce the target numerators modulo that address's step, rather than giving each fractional bit its own expensive block. The signed overlap calculation from the [missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) gives short certificates for all representatives. As in the earlier saturation result, the prices are minimum padded degrees, not nominal degrees obtained by adding common padding to the same discrepancy.
