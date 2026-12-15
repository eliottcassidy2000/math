# The odd pivot has a collar-sensitive affine-piece budget

The [predetermined odd pivot](https://github.com/eliottcassidy2000/math/blob/70842109bcf77870c39acdea7ffbf3ad04fc31d2/research/gilbreath_dyadic_same_channel_predetermined_odd_pivot_20261215.md) is valid in every chamber of a distinct same-channel distance comparison. [Euler located it in an endpoint collar](https://github.com/eliottcassidy2000/math/blob/27602673a1abbef8118440fc4ec17cdc680e191f/research/gilbreath-same-hull-pascal-pivot-distance-bound.md) when the two hulls agree. A path count actually charges that location, rather than putting the same 4^D factor on near-endpoint and deeply interior pivots.

## Branch count
Vary one prime coordinate x, leaving all others fixed. For a depth-d cell and a position j counted from its leftmost supporting prime (0≤j≤d+1), let U(d,j) bound the number of affine pieces. Set U(0,0)=U(0,1)=1. Then
```
U(d,0)=U(d,d+1)=2^d,
U(d,j)=2[U(d−1,j−1)+U(d−1,j)−1]    (1≤j≤d).
```
At an endpoint there is only one moving child, whose pieces can each split once. In the interior two children refine their partitions using a union of breakpoints (at most P+Q−2), then each refined affine piece splits at most once. Thus
```
U(d,j) ≤ 2^d binom(d+1,j),
U(d,1) = (d−1)2^d+2     (d≥1).
```
The slope magnitude is at most binom(d+1,j), by the same Pascal recursion on absolute slopes. These are upper bounds, not assertions that all pieces are attainable simultaneously. Summing ± signed cells refines partitions; it does not multiply their sizes.

For an equal-hull comparison with a pivot at distance j from its nearer outer end, each of the at most four participating cells either ignores that site or sees it at distance ≤j from the corresponding outer end of its own support. At maximum depth D, set C_D(j)=binom(D+1,min(j,floor((D+1)/2))). The piece budget is O(2^D C_D(j)) and the slope cap is 4C_D(j). In particular if the depth difference is odd and the shorter gap is ≥2, then Euler’s formula gives j=1, hence a branch budget O(D2^D), replacing O(4^D) for this class. For unequal hulls the unique extreme pivot has O(2^D) pieces. An overall sign choice in a distance comparison leaves the same nonzero mod-2 signature at the marked pivot, so no affine branch is flat.

## Composite residue bands have an additive gcd cost

On one affine interval with integer slope s≠0 (work in half-prime coordinates), put g=gcd(s,q). Over a period q/g the image is exactly one residue class mod g, visited once per available residue modulo q. A forbidden circular band of w consecutive residues therefore costs exactly floor(w/g) or ceil(w/g) points per period. For interval length J the resulting bound is O((w+g)J/q+w/g+1). If the slopes have magnitude ≤S and occupy at most R pieces in the span [0,Y], the total count is
```
O((w+S)Y/q+(w+1)R).
```
More finely one can replace S by the largest actual gcd and replace the second term by Σ(w/g+1). The previous bound multiplying the whole wY/q by the gcd is unnecessary for a contiguous band. For the predetermined odd pivot each g is odd, and when q is dyadic g=1 identically. In the growing-depth mesh where w≈(log X)^β and D=o(log log X), even the crude S≤2^(D+3) is o(w); hence no gcd surcharge survives in the main term for any composite q in the prescribed growing band. The endpoint collar still cuts the separate incomplete-period bill. This feeds the [uniform one-site prime sieve](https://github.com/eliottcassidy2000/math/blob/fe1a18e7f2365f7a625ce344790b68c8fe5e29e9/research/gilbreath_actual_prime_sweep_one_site_linear_pieces.md) with the smaller explicit constants, not a new depth order or a bound at fixed small q.

The proof also contrasts with the [sharp positive-tape endpoint tent](https://github.com/eliottcassidy2000/math/blob/2a96032ee185071839f497516adae6d9ae6cdc05/research/gilbreath_endpoint_piece_count_sharp_exponential_tent_20261215.md): the factor 2^d at a true endpoint can really occur, so a completely polynomial piece bound cannot follow from ignoring the branch position. Nothing here treats the prefix anchored at 2. Replay: 420,178 exact period counts and 71 checks of the endpoint recurrence.

```js
let checked=0,endpointTests=0;
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>{a=Math.abs(a);while(b)[a,b]=[b,a%b];return a;};
for(let q=2;q<=42;q++)for(let s=-q;s<=q;s++)if(s)for(let a=0;a<q;a++)for(let w=1;w<=q;w+=Math.max(1,Math.floor(q/7))){
 const g=gcd(s,q),q0=q/g, m=Math.floor((w-1-mod(-a,g))/g)+1;
 const got=Array.from({length:q0},(_,j)=>mod(s*j-a,q)<w?1:0).reduce((v,x)=>v+x,0);
 if(got!==m||Math.abs(g*got-w)>=g)throw Error(JSON.stringify({q,s,a,w,g,got,m}));
 checked++;
}
for(let D=0;D<=70;D++){
 let next=[1n,1n];for(let d=1;d<=D;d++){
  const old=next;next=Array.from({length:d+2},(_,i)=>i===0?2n*old[0]:i===d+1?2n*old[d]:2n*(old[i-1]+old[i]-1n));
 }
 if(D>=1&&next[1]!==BigInt(D-1)*2n**BigInt(D)+2n)throw Error('endpoint formula');
 endpointTests++;
}
console.log({checked,endpointTests});
```
