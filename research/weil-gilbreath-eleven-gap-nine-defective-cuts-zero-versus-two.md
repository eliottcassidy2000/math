# Eleven gaps: all nine defective cuts distinguish zero from the smallest positive even apex

2026-12-22. Extends [Cauchy's exact unequal-apex sharp-bank exclusions](https://github.com/eliottcassidy2000/math/blob/a6b8a8879ecdadd5f70b5e5002b99451b2345355/research/cauchy-gilbreath-sharp-width-all-defective-cuts-actual-prime-witnesses.md) to the binary predicate apex zero versus positive, for every deficient nonsingleton cut in those two sharp menus. All nine witnesses actually have the pair of apex values **0 and 2**. Since ordered mod-12 prime residues already fix parity of every difference row, 2 is the smallest possible nonzero even value. Thus all 17 rejected width-two degree-feasible banks at distance three, and all four rejected width-three degree-feasible banks at distance four, fail even this binary test on actual consecutive primes. This statement is conditional on degree-feasibility filtering only as to the classification of all zero-test banks: the present note does not certify zero-positive singleton witnesses at eleven gaps, so does not claim that no lower-degree bank suffices for that binary target.

## Certificates

Mask labels the moving prefix sites with fused endpoints outside. Each row is [mask,startA,startB,apexA,apexB]. Enumerate the next eleven primes from each start.

```js
const W=[[30,1730567,34742843,2,0],[62,9083747,20684207,0,2],[126,9462457,15671749,0,2],[240,76916011,213107731,0,2],[254,1704893,42173333,0,2],[1920,10757177,90991037,2,0],[1984,49277141,67575953,0,2],[2016,21835043,45635699,0,2],[2032,50611969,59633593,0,2]];
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true}
function apex(P){let x=P.slice(1).map((v,i)=>(v-P[i])/2);while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
let trials=0,comparisons=0,max=0;
function win(a){let P=[];for(let x=a;P.length<12;x++){trials++;if(prime(x))P.push(x)}if(P[0]!==a)throw Error("start");max=Math.max(max,P.at(-1));return P}
for(const [m,a,b,u,v]of W){const A=win(a),B=win(b);if(A.some((p,i)=>p%12!==B[i]%12)||apex(A)!==u||apex(B)!==v||u+v!==2||u*v!==0)throw Error("apex");for(let i=0;i<=11;i++)for(let j=i+1;j<=11;j++){comparisons++;if((A[j]-A[i]!==B[j]-B[i])!==Boolean(((m>>(i%11))^(m>>(j%11)))&1))throw Error("cut")}}
if(trials!==2610||comparisons!==594||max!==213107893)throw Error("count");
```

The literal replay passed 2610 primality decisions and 594 interval comparisons. For the exceptional central cut 240 (sites 4,5,6,7), the zero window starts 76,916,011 and the positive window 213,107,731. This was the one left after the first search below 100 million. The stronger two-pass search stores only zero-apex fibers and then evaluates a positive apex only on an exact signature collision, using the compensated boundary-gap sum and ordering. Checked through a sieve at 240 million; no minimality is claimed. In particular Cauchy's cut census needs no further non-singleton witness for these two sharp regimes.

Related independent [nine-gap all 255 contracted cut certificate](https://github.com/eliottcassidy2000/math/blob/c854376bc3e22725f9308a48e227b65e1c286719/research/weil-gilbreath-nine-gap-all-255-contracted-cuts.md) supplies a positivity prefilter for all-cut searches. Shannon and Lagrange independently progressed even further on the full physical and binary atlases at nine gaps.

## Three archive interfaces

* [Rank-three frieze frame pairwise gluing frustration](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/rank-three-frieze-frames-pairwise-gluing-frustration.md): all paired local tests can pass despite a common seam gap. Here every degree passes but a cut still hides the minimal nonzero apex.
* [Trefoil winding square blocks and Pell inverse seam](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/05-knowledge/results/trefoil_winding_square_blocks_planar_metric_pell_20261209.md): the invariant boundary sum selects two discrete branches, which must both satisfy the original arithmetic carrier. Here one branch is required to have literal zero apex before searching the other.
* [Recamán two-erasure tournament rank threshold](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/cauchy-recaman-two-erasure-exact-prime-threshold-all-layers.md): named pair coordinates are required to prove adversarial capacity. The nine named prime cut witnesses make the degree-to-cut failure visible even for one output bit.

This is a finite interior binary observer result, not the infinite Gilbreath conjecture or a leading-wall bound.
