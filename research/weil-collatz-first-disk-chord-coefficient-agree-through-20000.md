# The first disk entry agrees with the first chord drop through 20,000 steps

The [chord and signed Collatz diagram](https://github.com/eliottcassidy2000/abstract-structures/blob/b1d9b04f788c39786b7116abc80f325577d31d5d/abstract-concepts/chorded-young-gauss-octant-collatz-height.md) exhibits a genuine *later* circle hit without descent: an eight-step block from 7 ends at 8. But that block has already dropped at an earlier prefix. In fact the three **first** events agree through 20,000 shortcut steps for every integer seed n≥2:
1. the first contracting coefficient of the parity word;
2. the first strict entrance of the affine mark into the disk (axes allowed);
3. the first true strict drop below n, equivalently strict inclusion below the chord.

Equivalently either all three first events occur at the same time at most 20,000 or none occurs by then. This is a finite-horizon instance of the [coefficient stopping time question recorded by Lagarias, Theorem C and discussion](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=9), not a solution at all horizons. The mechanism below is for the ordinary plus shortcut and the seed's own minimum; it is different from the separate [marked 144/1440 affine-arm wall](https://github.com/eliottcassidy2000/math/blob/1110f3a1a878eda456fd695b47cc00154b327e49/research/littlewood-collatz-144-1440-exact-first-hit-wall.md).

## A uniform finite exception table from the first coefficient drop

Write the j-step output as (An+C)/M with A=3^k, M=2^j, k the number of odd steps, and C≥0. Before the first prefix with A<M, the first mark coordinate An is already at least Mn (the disk radius) and the actual orbit is at least n. When the actual orbit first drops, both nonnegative mark coordinates sum to less than Mn, so their Euclidean norm is also less. This sandwiches the disk entry between the coefficient event and the true event.

At a first coefficient drop, every one of the k additive contributions has normalized weight at most one third, since the previous prefix slope is at least one. More precisely for zero-based positions i, with k_i the number of earlier odd steps,
```
C/A = (1/3) Σ_(odd positions i) 2^i/3^k_i ≤ k/3.
```
Hence n>kA/[3(M−A)] guarantees true descent at the first coefficient event, using only its two integers A,M. A first coefficient drop can only be an even step. Therefore k= floor(j log_3 2), and for j>1 a possible first-drop time must be one at which that floor increases; otherwise the previous step already had contracting coefficient. The lone j=1 case has k=C=0 and needs no exception.

Scan those coefficient times with exact powers, independent of the seed. Through 20,000 the largest floor of kA/[3(M−A)] is **17,302,830**, occurring at j=19,457 with k=12,276. Every larger seed is therefore settled analytically through this horizon. The finite remainder 2≤n≤17,302,830 agrees at every first event by the exact verifier below; the latest first event there is step 287 at 13,421,671. Every even seed drops trivially at step one. The largest odd-orbit value touched during this verification is 30,171,305,459,816, well below the guarded exact-integer range.

The same inequality makes clear why enlarging an arbitrary rectangle is not the main issue: small coefficient gaps M−A and the carry from a legal prefix must occur at the *same* address. This uses the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md), [common physical slot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), and [marked wedge first-hit geometry](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/research/collatz-marked-wedge-petersen-holonomy-and-first-crossing.md). A later rounded hit still need not imply descent. The result does not claim any given large seed has a first event by this horizon.

```js
const H=20000,K=new Uint16Array(H+1);
let p=1n,q=1n,k=0,B=0n,D=1n,where=0,kk=0;
for(let j=1;j<=H;j++){
 q*=2n;
 if(3n*p<q){
  p*=3n;k++;
  const b=BigInt(k)*p,d=3n*(q-p);
  if(b*D>B*d){B=b;D=d;where=j;kk=k;}
 }
 K[j]=k;
}
const cap=Number(B/D);
if(cap!==17302830||where!==19457||kk!==12276)throw Error("coefficient cap");
let latest=0,arg=0,peak=0;
for(let n=3;n<=cap;n+=2){
 let x=n,o=0,j=1;
 for(;j<=H;j++){
  // x is always below 2^51, so 3*x+1 and both exact halvings are safe.
  const e=x%2;o+=e;x=e?(3*x+1)/2:x/2;
  if(!Number.isSafeInteger(x)||x>=2**51)throw Error("width");
  if(x>peak)peak=x;
  if((x<n)!==(o<=K[j]))throw Error([n,j,x,o]);
  if(x<n)break;
 }
 if(j>H)throw Error("uncompleted finite fixture");
 if(j>latest){latest=j;arg=n;}
}
if(latest!==287||arg!==13421671||peak!==30171305459816)throw Error("fixture");
```
