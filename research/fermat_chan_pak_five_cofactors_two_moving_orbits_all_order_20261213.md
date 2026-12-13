# Five prime cofactors exhaust the two-orbit window through 4,375,255
     
**Exact all-order cutoff in the rotational lane.** If 11≤p≤4,375,255 is prime and a tournament has H=7p and an order-seven automorphism moving at least two orbits, then
     
`p ∈ {2158693,2163467,3513421,3520009,3550843}`.
     
All five occur. Every such witness has exactly two moving orbits. Its strong component containing them is the bare 14-vertex pair. The rest is only ordered transitive padding. This is not a completeness statement for the general Chan–Pak spectrum or even for order-seven witnesses with a single moving orbit.

## Proof
     
1. **Charge the mixed pair first.** Fixed vertices see each moved orbit uniformly. If all cross-orbit banks were uniform, independently rotating any two moved orbits would give a group of order 49 acting freely on Hamiltonian words. That implies 49 | H, impossible. A mixed pair U is itself strong (each cyclic interior is strong and there are arcs both ways). The exact bare-pair floor is 4,698,337. Any third orbit has H≥175. Path-shuffle supermultiplicativity for disjoint induced subtournaments then gives H≥822,208,975, even before adding fixed vertices. Thus there are exactly two moved orbits. Refer to [Shannon's first mixed-pair interval](https://github.com/eliottcassidy2000/math/commit/25f38e1d05be68980ce2e3ba390482e7ece14672) and [Session 196's path shuffle](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/session196/orbit-spectrum/PROOF.md).
     
2. **No fixed vertex can split the pair in this interval.** Suppose fixed vertex x sees the moving orbits differently. V=U+x is strongly connected and, by [Euler's scan](https://github.com/eliottcassidy2000/math/commit/ee1bee7f251c31b3a71fa7a061aed876c4866524), H(V)≥20,417,859. Let W be its strong component in the full tournament. Proper strong enlargement gives H(W)>H(V) (Session 196). The [Session 214 positive induced-extension gap](https://github.com/eliottcassidy2000/math/blob/a89fb92bd5dc05b2d1bd8d96ae47a1144d1ee938/05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md#1-a-constructive-shuffle-closes-the-general-extension-bound) then gives H(W)≥(3H(V)+1)/2≥30,626,789, already outside the bound H≤30,626,785. So W=V. As W is itself rotation-invariant and H(W)/7>1, all other components must have H=1. This leaves exactly the 15-vertex scan, which has **no prime quotient below 9,777,541**, well above the current window. No monotonicity alone is being used to exclude larger hosts.
     
3. **If every fixed vertex sees the two orbits alike, U is a module.** If the marked quotient strong component is nontrivial it has ≥3 Hamilton paths, and a directed Hamilton cycle through the mark supplies a valid skeleton with two copies of the mark and every other vertex once. Splitting any Hamilton word of U at one of its 13 gaps gives a distinct ordered two-run cover. Therefore the expanded component has H≥(3+13)H(U)≥75,173,392, outside the window. If the marked component is a singleton the rest must again have H=1 by primality. Only the bare-pair scan remains.
     
## Transparent finite part
     
Normalize the first interior by scaling to one of the two types; keep all eight interiors on the second side. Independent choices of the two origins allow rotation of the seam word, so only its least binary necklace representative is needed. The 288 mixed tests must be evaluated for the bare pair and the distinguished fixed vertex in each orientation. Ordered-endpoint subset DP with integer additions computes the exact tables. Representatives of the five bare heights in that encoding are:
     
| H | a | b | seam mask |
|--:|--:|--:|--:|
| 15110851 | 0 | 1 | 9 |
| 15144269 | 3 | 3 | 3 |
| 24593947 | 0 | 3 | 7 |
| 24640063 | 0 | 4 | 19 |
| 24855901 | 0 | 0 | 7 |

These five bare values were already archived; [Kaczynski's paired witnesses](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de) also realize all five prime endpoints. The new point is the all-order exclusion of all other values in this larger interval, using the induced growth gap after the first distinguished fixed vertex.

```js
const H=(a,b,s,mode)=>{const N=mode?15:14,S=1<<N,ad=new Uint16Array(N),d=new Int32Array(N*S);for(let i=0;i<7;i++){for(const x of a)ad[i]|=1<<((i+x)%7);for(const x of b)ad[i+7]|=1<<(7+(i+x)%7);for(let x=0;x<7;x++)if(s>>x&1)ad[i]|=1<<(7+(i+x)%7);else ad[7+(i+x)%7]|=1<<i;if(mode===1){ad[i]|=1<<14;ad[14]|=1<<(i+7)}if(mode===2){ad[i+7]|=1<<14;ad[14]|=1<<i}}for(let j=0;j<N;j++)d[(1<<j)*N+j]=1;for(let m=1;m<S;m++){let z=m;while(z){let e=z&-z;z^=e;let j=31-Math.clz32(e),v=d[m*N+j];if(!v)continue;let k=ad[j]&~m;while(k){let x=k&-k;k^=x;d[(m|x)*N+31-Math.clz32(x)]+=v}}}return d.slice(-N).reduce((x,y)=>x+y,0)};
const A=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const canon=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const prime = n=>{if(n<2||!Number.isInteger(n))return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
let minBare=Infinity,minTagged=Infinity,minTaggedPrime=Infinity,tested=0;
const bare=new Set();
for(const a of [0,3])for(let b=0;b<8;b++)for(let s=1;s<127;s++)if(canon(s)){
  tested++;
  const h=H(A[a],A[b],s,0);
  minBare=Math.min(minBare,h);
  if(prime(h/7))bare.add(h/7);
  for(const q of [1,2]){
    const g=H(A[a],A[b],s,q);
    minTagged=Math.min(minTagged,g);
    if(prime(g/7))minTaggedPrime=Math.min(minTaggedPrime,g/7);
  }
}
const arr=[...bare].sort((a,b)=>a-b);
if(tested!==288||minBare!==4698337||minTagged!==20417859||minTaggedPrime!==9777541||
   arr.join()!=='2158693,2163467,3513421,3520009,3550843')throw Error('certificate');
```

## Transitive-face comparison of the five strong cores

Following [Hardy's separate one-module topology comparison](https://github.com/eliottcassidy2000/math/blob/53550d4599da1d1ad8c997800d1afbe9215837ff/research/hardy_chanpak_seven_module_flag_link_transfer_20261213.md), take all transitive subsets, including their proper faces. Over F₂ the complete 28 retained normalized bare charts have these per-height outputs, constant across charts at the same height:

| p | face counts, by dimension 0 upwards | nonzero reduced Betti numbers |
|--:|---|---|
| 2158693 | 14,91,266,343,182,35 | β₃=8 |
| 2163467 | 14,91,266,343,196,42 | β₃=1 |
| 3513421 | 14,91,252,273,98,7 | β₃=8 |
| 3520009 | 14,91,252,259,84,7 | β₃=8 |
| 3550843 | 14,91,252,385,350,189,56,7 | β₁=1 |

The first two prime cores agree on the whole f-vector through tetrahedra, but differ eight-to-one in third homology rank. The first transitive padding vertex cones off the whole complex, so the statement must be made on the canonical strong core. It is neither a homotopy-type classification nor a spatial embedding. Replay: generate adjacency exactly as above; starting with the empty subset transitive, declare s transitive iff it has some vertex beating all of s−v and s−v is transitive. Store all such subsets by size. For each subset s of size k+1 place a 1 in the row indexed by each s−v in the boundary matrix of degree k. Binary elimination by the first nonzero row gives rank r_k. Subtract r_k+r_{k+1} from the kth face count, then subtract one in degree zero to reduce. Retaining the three comparison coordinates (H, truncated face vector, attaching ranks) avoids identifying combinatorial population with topology.
