# A single normalized Gilbreath limit supports many mask sequences

Keep the width-eight prefix (50,10) repeated four times, eight 210s, then (770,10) repeated four times. For the continuation, allow either a full block of eight copies of its mark E≡90 mod 120 or an alternating block (E,10) repeated four times with E≡50 mod 120. Each uses the same filler 10 and scale 40. Require a local first hit at depth eight at every seam and joint wheel admissibility of every finite prefix. Write D_j for the j-th mark.

The [full-only ray proof](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md) shows that the normalized limits L=lim D_j/2^j form a closed ray in the full-only model. Two stronger statements hold:

1. **Fix any infinite schedule of full and alternating masks** after the given prefix. Its limit set is a closed ray [L_schedule,∞). The endpoint is attained. For any L above that endpoint, there is a Cantor set of mark trains with that exact L even with this entire mask schedule fixed.
2. Minimize over all mask schedules and call the new endpoint L_mix. For any L>L_mix there is a finite prefix from which **every** future schedule can be realized at this very same L. Moreover for every real B above an absolute threshold, one can impose the tube j^B ≤ L·2^j−D_j ≤ 3j^B/2 after that prefix. For every prescribed mask schedule on the continuation, the logarithm of the number of length-N prefixes in that tube that extend to L is
```
B N log N + O(N log log N).
```
   The same leading asymptotic holds if either mask is allowed at each step. These are two different kinds of freedom: the type schedule and the actual integer marks.

## Retaining the same named omissions works for either mask

At a prime p≥7 fix any omitted residue r of the current prefix, whose last address is x. A new full block adds x+iE for i=1,…,8. It imposes at most eight forbidden residues of E, and E=0 is safe. An alternating block adds
```
x+iY, x+iY−10   (1≤i≤4),   where Y=E+10.
```
If r≠x−10, the choice Y=0 is safe because r≠x as well. If r=x−10, the odd addresses exclude only Y=0, and the even addresses exclude at most four other residues. Thus at p≥7 the alternating forbidden set is never full either. This last case is needed: simply asking the alternating block to have zero return can fail. The prescribed arithmetic progression for E is invertible as a parameter change at every p≥7. At 2 and 5 both continuations are stationary. At 3 either a full block is stationary or the alternating block visits only exactly the same relative residues 0 and 2 as the first block and returns to 0. The given prefix already avoids 1 mod 3 in offset coordinates.

Take z=8j+O(1) for the next block. For any newly relevant prime the prefix is shorter than p, so choose a missing residue there. For both types the normalized forbidden residue model has f_p≤8 and f_p<p. The [fundamental lemma used by the ray proof](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) therefore gives the same **count**, not just a nonempty interval: in every interval of E of length ≫ j^B for any sufficiently large fixed B, there are ≫ j^B/(log j)^8 legal E of the chosen type when the interval length is a fixed positive multiple of j^B. More explicitly, in the progression variable choose level D=z^s for s a sufficiently large absolute constant. The CRT remainder sum through D is O(D(log D)^7) and the density is ≫(log z)^−8. Take B>s+2. All constants are uniform in the legal predecessor, in the retained omissions, and in the selected mask. The arithmetically checked interval need not itself enforce the first hit; the tube below does so.

## Enter the tube once, then retain all its branches

The first-hit condition for these marked full or alternating blocks is D_(j+1)>2D_j, by the [local seam formula](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md). For a fixed type schedule choose the optimal legal length-j prefixes. Their normalized minima increase and have a bounded limit by the uniform continuation bound just proved (try the interval immediately above 2D_j). All their marks are bounded coordinatewise by that limit times 2^j at the respective index, so the usual finitely branching compactness argument produces an endpoint train. Exactly the same proof works when the schedule is free: there are still finitely many bounded marked choices at any fixed index. No assumption of greedy optimality is needed.

For any L strictly above the relevant minimum, start with a long prefix of an endpoint train. Its deficit relative to L·2^j grows at least as a positive constant times 2^j. The first tube interval is therefore entirely above the strict-doubling threshold. At subsequent stages put
```
I_j = [ L·2^j − 3j^B/2, L·2^j − j^B ].
```
For large j every choice in I_(j+1) exceeds twice every choice in I_j because 3(j+1)^B/2<2j^B. Consequently all legal marks found by the sieve in the next tube interval are genuine continuations, and *all* their infinite continuations in the tube have exactly the same limit. In the free-schedule case, after the chosen finite prefix any desired schedule can now be prescribed, including a schedule chosen adaptively in response to the realized marks.

Every node in the tube has between c j^B/(log j)^8 and C j^B children of each allowed type. Take a product of the bounds and sum their logarithms. The upper error is O(N), and the lower error is O(N log log N), proving the count. Picking two distinct children at every node gives a closed copy of the space of infinite binary strings with its prefix topology. This does not assert nonuniqueness of the endpoint, nor recovery of a continuation whose marks are taken from actual consecutive prime gaps.

The [September archive](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/05-knowledge/results/forest_20260926_gilbreath.md) already separates a causal trace from its numeric source. The [joint-wheel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erased-switch-joint-prime-wheel-moments.md) explains why the CRT on complete periods alone cannot supply these short interval counts. As a finite check, the local exclusion split is replayed below for primes through 97. The theorem's uniform bounds do not use the replay.

```js
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const mod=(a,p)=>(a%p+p)%p;
for(let p=7;p<=97;p++)if(prime(p))for(let d=1;d<p;d++){
 const F=new Set(), A=new Set();
 for(let x=0;x<p;x++){
  for(let i=1;i<=8;i++)if(mod(i*x,p)===d)F.add(x);
  for(let i=1;i<=4;i++)if(mod(i*x,p)===d||mod(i*x-10,p)===d)A.add(x);
 }
 if(F.size>=p || A.size>=p || F.size>8 || A.size>8)throw Error([p,d]);
 if(d===mod(-10,p)?(!A.has(0)||A.size>5):A.has(0))throw Error([p,d,'return']);
}
```
