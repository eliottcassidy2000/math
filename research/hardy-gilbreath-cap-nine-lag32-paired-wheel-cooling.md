# The lag-32 paired wheel forces eventual binary cooling for the cap-nine interior

Consider a run of actual consecutive odd primes whose full gaps lie in {2,6,10,14,18}. [Gauss](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md) proves that by difference depth 32 the full-gap interior takes only 0,4,8. A [separate wheel bound](https://github.com/eliottcassidy2000/math/blob/05b8b0d9444001f7d77716ac4e27552a4c3cdd9d/research/lagrange-gilbreath-odd-cap-nine-uniform-wheel-367.md) limits the input run to 367 gaps; that alone would only remove 8 at depth 367, vacuously because there are then no cells.

The lag-32 constraint is much stronger: the wheel through 17 permits at most **231 consecutive parity-zero cells in the depth-32 row**. Therefore **8 cannot occur at depth 263 or later**, wherever that many differences exist. At those depths the actual integer row is again exactly binary up to factor four, and follows XOR afterwards. This is an unconditional *interior* result on a fixed finite alphabet, not the prime-2 wall, or a sharp cooling depth.

## Why paired paths detect the high layer

Write an odd site as 2j+1 and its five possible steps in j as 1,3,5,7,9. A gap's reduced bit is ((g−1)/2) mod 2, for half-gap g, so equality of two reduced bits means equality of the two half-gaps modulo four. At dyadic depth 32 the parity stencil has just its two endpoints, hence a zero at position i means equality of original reduced bits at i and i+32. By the [even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md), a later 8 at depth 32+t requires t+1 such equalities in a row. One odd initial cell in the ternary cone kills the high bit.

Consequently a parity-zero run of length ℓ gives a synchronized pair of wheel paths of ℓ steps. At each pair of endpoints write positions (j,j+d). Their separation is the sum of exactly 32 half-gaps of the actual word, so d is even and between 32 and 288. Moreover, at least 33 allowed sites must lie in the inclusive interval [j,j+d]. The two half-steps s,t in each move must agree modulo four. We relax the overlap between the two paths: being a wheel pair is necessary but not sufficient. An upper bound in this larger graph still applies to the true zero run.

## Exact dynamic program on a finite wheel cut

The wheel cut through prime 13 uses period M=15015 and begins at 4729. The preceding nine blocked indices repeat each period, so no half-step can cross a cut. Translate both paths in the same way and enumerate the blocked residue for 17 in the cut. As the first endpoint increases along any edge, the paired graph is acyclic. Compute the longest path ending at every state (i,h), where i is first endpoint relative to the cut and d=32+2h. The predecessors are (i−s,h+(s−t)/2) for allowed half-steps s,t equal mod four. Check both allowed endpoints and the inclusive count of allowed sites between them. No prime factorization or search up to a numerical height is required.

The per-phase maxima (blocked residue 0 to 16 at prime 17) are
```
165,190,129,175,175,167,190,165,225,168,165,231,165,231,165,168,225
```
The 13-wheel alone gives 779 paired steps, so the obstruction here is the additional arithmetic phase rather than just the bounded range of d. Small actual starts at or below 23 are covered by the pinned direct sieve and have at most three gaps, so cannot supply a depth-32 cell in the first place.

## Replay

```js
const run=()=>{
const g=[1,3,5,7,9],M=15015,cut=4729,A=new Uint8Array(M).fill(1),W=129;
for(const p of [3,5,7,11,13])for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const transitions=[];for(const s of g)for(const t of g)if(s%4===t%4)transitions.push([s,(s-t)/2]);
const D=new Int16Array(M*W),V=new Uint8Array(M);
const one=(Q,R)=>{D.fill(-1);for(let i=0;i<M;i++){let j=i+cut;V[i]=+(A[j%M]&&Q.every((p,k)=>j%p!==R[k]));}
const prefix=new Int16Array(M+1);for(let i=0;i<M;i++)prefix[i+1]=prefix[i]+V[i];let best=0,winner=null;
for(let i=0;i<M-32;i++)if(V[i]){
const u=Math.min(128,Math.floor((M-1-i-32)/2)),z=i*W;
for(let h=0;h<=u;h++)if(V[i+32+2*h]&&prefix[i+33+2*h]-prefix[i]>=33){
let b=-1;for(const [s,k]of transitions)if(i>=s&&h+k>=0&&h+k<W){const d=D[z-s*W+h+k];if(d>b)b=d;}
const a=b+1;D[z+h]=a;if(a>best){best=a;winner=[i+cut,32+2*h];}
}}
return {R,best,winner};
}
return {b13:one([],[]),b17:Array.from({length:17},(_,r)=>one([17],[r])).sort((a,b)=>b.best-a.best)}
};
const result=run();
if(result.b13.best!==779||Math.max(...result.b17.map(x=>x.best))!==231)
 throw Error("paired-wheel census");
```

## Stronger cutoff using the wheel through 19

Keeping the inclusive 33-mark test and applying the additional residue modulo 19 reduces the longest paired path to **121 steps**. Consequently every actual interior row for this alphabet is in {0,4} from depth **153** onward. The 323 phase-pair tests give these maxima by residue at 17 (maximized over the blocked residue at 19):

    107,109,97,115,115,96,109,107,121,98,114,89,99,92,108,98,121.

The two maximal pairs of phase residues are (8,0) and (16,9). To replay simply extend the function above: before its final return, call `one([17,19],[a,b])` for all 0≤a<17 and 0≤b<19. The coordinate convention is the absolute local index j=i+4729; changing the cut changes the names of the residue pairs but not the maximum. This still relaxes exact 32-step reachability between the paired endpoints, so 153 is an upper cutoff, not an attained sharp example.

## Final checked cutoff here: depth 139, using prime 23 selectively

Of the 323 paired phases through 19, only 22 have paired-path maximum greater than 105. Adding 23 cannot create transitions: the endpoint wheel only loses sites, and the inclusive 33-site test can only become stricter. It therefore suffices to add the 23 possible blocked residues to those 22 phases. The remaining phases are already bounded by 105. For the refined phases, the maxima over the 23 residues are:

```
(0,17):93  (1,12):77  (1,17):107  (3,3):79  (3,12):81
(4,6):79  (4,16):73  (6,11):107  (6,15):103  (6,16):74
(7,11):93  (8,0):65  (8,16):89  (10,0):72  (10,4):72
(10,10):67  (10,13):67  (10,17):103  (14,8):103  (14,11):103
(16,9):67  (16,12):89
```

The overall upper bound is thus **107 consecutive parity-zero cells at depth 32**, and **no 8 can remain at depth 139**. The two relaxed maxima are in blocked triples (1,17,15) and (6,11,22). In the replay use `one([17,19,23],[a,b,c])` only when the corresponding 19 result exceeds 105. No actual run is claimed at the bound, and no step of this argument extrapolates beyond the odd cap-nine alphabet.
