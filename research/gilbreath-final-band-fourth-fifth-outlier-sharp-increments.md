# Sharp fourth and fifth exception gains in the final dyadic band

Extend the [sharp third-exception bound](https://github.com/eliottcassidy2000/math/blob/d3d6a3c5274c670c9746b910b843439b3b355331/research/gilbreath-final-band-third-outlier-sharp-increment.md). For P=2^m, the largest saving from a fourth exception is 3P/8 (m≥4), and from a fifth it is 5P/16 (m≥5). At P=1024 the fourth can still save 384 flips; the fifth falls to 320. The gains are synthetic maxima, not prime census values.

The raw edit metric for the final band is Hamming distance on the P−1 nonzero low addresses. A set of at most k exceptions gives the XOR of at most k Boolean monomials: a named exception at address a toggles all its supersets in the inverse Pascal transform. The omitted zero address is absorbed by choice of target color. Let C_k be this set of targets. For arbitrary x and a nearest z in C_k, triangle inequality gives d(x,C_(k−1))−d(x,C_k)≤d(z,C_(k−1)); conversely x=z realizes the right-hand side. So work only on exact k-exception targets.

If a target uses a term of degree at least two, dropping it costs at most P/4. Targets with fewer than k terms cost zero. The only remaining targets are parity of k distinct address bits, or complemented parity of k−1 bits (one term is the empty monomial). Fix the unrelated bits. Restricting any approximation to the remaining small cube cannot increase its monomial count; repeated terms cancel. All fibers except the zero fiber are full cubes, and the zero fiber is punctured at its zero address. Conversely any small-cube approximation can repeat on all fibers.

Exact small-cube distances to at most k−1 monomials:

| k | Target | Full cube | Punctured cube |
|---:|---|---:|---:|
| 4 | parity on 4 named bits | 6/16 | 6/15 |
| 4 | complemented parity on 3 bits | 2/8 | 1/7 |
| 5 | parity on 5 named bits | 10/32 | 10/31 |
| 5 | complemented parity on 4 bits | 4/16 | 3/15 |

In each row one approximant attains both minima. The monomial bitmask lists are respectively [1,14], [1,6], [3,12,21,26], [1,2,12]. The parity cases give respectively 6P/16 and 10P/32; the complemented cases give P/4−1. Thus among exact targets only the pure parity cases attain the corresponding maxima. No such classification is asserted for general inputs outside C_k.

The following exhaustive proof kernel enumerates at most 41,449 supports in any one cube and distinguishes the mismatch at the punctured position.

```js
function base(d,K,flip){
 const P=1<<d,J=[],A=[Infinity,Infinity],B=[Infinity,Infinity],counts=[0,0];let x=0n;
 const count=v=>{let q=0;while(v){v&=v-1n;q++}return q};
 for(let r=0;r<P;r++)if((count(BigInt(r))+(flip?1:0))&1)x|=1n<<BigInt(r);
 for(let a=0;a<P;a++){let z=0n;for(let r=0;r<P;r++)if((a&r)===a)z|=1n<<BigInt(r);J.push(z);}
 function go(i,k,z){let w=z^x,a=Number(w&1n),b=count(w);if(b<A[a]){A[a]=b;counts[a]=0;}if(b===A[a])counts[a]++;B[a]=Math.min(B[a],b-a);if(k)for(;i<P;i++)go(i+1,k-1,z^J[i]);}
 go(0,K,0n);return {d,K,flip,A,B,counts};
}
const got=[base(4,3,false),base(3,3,true),base(5,4,false),base(4,4,true)];
if(String(got.map(a=>[Math.min(...a.A),Math.min(...a.B)]))!=="6,6,2,1,10,10,4,3")throw Error(JSON.stringify(got));
console.log(got);
```
