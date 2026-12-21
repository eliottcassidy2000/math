# Wrong-height adjacency fence: exact prime-cap bracket 613–769

Kaczynski, 2026-12-21. Improve [Euler's explicit adjacency fence](./euler-gilbreath-row238-consecutive-prime-alias-dickson.md), keeping its fixed original-wheel intercept 1955268054811. The original construction used 122 extra residue classes with largest prime 1117. There is now an explicit alternative with 124 classes and maximum **769**. A small *integer weighted dual certificate* rules out every cap at most 610, so the optimal largest extra prime lies in [613,769] for this fixed intercept and at most one residue class per prime. This is an unconditional finite cover computation and a conditional prime-realization statement, not a counterexample to the conjecture.

Use the marked offset set Q and original wheel from Euler's note. Its initially uncovered even offsets form a sorted set U of size 490. A row (p,r) may be selected only if p is a new prime and r mod p avoids all of Q. It covers the members of U congruent to r. At most one row per prime can be selected (one CRT origin).

## Explicit upper certificate (124 rows)

```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,18],[53,36],[59,26],[79,42],[83,29],[89,48],[97,65],[101,37],[103,94],[107,44],[109,54],[113,64],[127,53],[131,74],[137,10],[139,99],[149,46],[151,28],[157,42],[163,47],[167,25],[173,116],[179,2],[181,71],[191,68],[193,90],[197,115],[199,88],[211,167],[223,5],[227,35],[229,219],[233,104],[239,58],[241,72],[251,122],[257,134],[263,203],[269,152],[271,6],[277,250],[281,102],[283,47],[293,28],[307,16],[311,147],[313,155],[317,141],[331,75],[337,48],[347,186],[349,313],[353,76],[359,307],[367,153],[373,327],[379,176],[383,162],[389,9],[397,290],[401,282],[409,328],[419,112],[421,130],[431,133],[433,82],[439,435],[443,172],[449,376],[457,430],[461,197],[463,309],[467,193],[479,48],[487,315],[491,333],[499,40],[503,477],[509,350],[521,60],[523,387],[541,156],[547,136],[557,289],[563,70],[569,530],[571,197],[577,32],[587,270],[593,582],[599,240],[601,465],[607,12],[613,68],[617,265],[619,251],[631,133],[641,568],[643,313],[647,372],[653,448],[659,22],[661,164],[673,224],[677,418],[683,307],[691,116],[701,329],[709,121],[719,435],[727,675],[733,150],[739,358],[743,594],[751,161],[757,52],[761,195],[769,42]]
```
All primes are distinct and outside the original wheel, all residue classes avoid Q, and every U element occurs in a selected class. In particular the previous maximum falls by 348, while the number of classes rises by two. This is a Pareto improvement in prime cap, not a claim that 124 is the minimum number of classes.

## Exact dual lower certificate

Give the 490 offsets in increasing order the base-36 digit weights in the following string (each character is one nonnegative integer weight):
```text
cc1b0055ik9lc0g07e0i00jj0807k0e0500c0bac03kh03h0d7000a0abkl00108060j07ke0cg00d030c30ai0000gddg0mic9e0e3bb900d0alkefll70eji00gef0jg0kkege80000f010blklj6kgjci0mgck00i050hji0k000fkj8jkghi0i0igmmgjjpj0d0jma0lbhg0g9k0ae0hpb800nmd0e0m0nn00gom0c0gfoj00b0ihikded00fin002n0gdijd0ihhjek0nm0f0k0dmfhkn7i09bi8ddl000elk890i06n0j6240ic0i030gj0fhii0hcj00040chdhkcdh7b0020bfn3000h500cc009j0edj0g0h0gimgfoj0c0ilfh0eio09eijk0i00h09ke0e0g900gh3mchei000fehc5fbl0l0c0bg0bm8c009h908g70mg8e001i0hkfi0dde1g9f0g0bbh
```
These total 4995. For each new prime p≤610, take the largest weight of any of its admissible residue classes. The sum of those maxima is 4982, strictly less than 4995. Thus even allowing every such prime to choose its best weighted class cannot cover all offsets. This is a certified inequality with small integer coefficients, independent of the numerical search used to discover the weights. The smallest prime above 610 is 613.

## Verification (with Q, wheel and x from Euler's note)

```python
U=sorted(d for d in range(0,4483,2) if d not in Q
         and all((x+d)%p for p in base))
assert len(U)==490
assert len(F)==124 and max(p for p,r in F)==769
assert len({p for p,r in F})==124
assert all(prime(p) and p not in base and all(d%p!=r for d in Q) for p,r in F)
assert all(any(d%p==r for p,r in F) for d in U)
W=list(map(lambda c:int(c,36),"cc1b0055ik9lc0g07e0i00jj0807k0e0500c0bac03kh03h0d7000a0abkl00108060j07ke0cg00d030c30ai0000gddg0mic9e0e3bb900d0alkefll70eji00gef0jg0kkege80000f010blklj6kgjci0mgck00i050hji0k000fkj8jkghi0i0igmmgjjpj0d0jma0lbhg0g9k0ae0hpb800nmd0e0m0nn00gom0c0gfoj00b0ihikded00fin002n0gdijd0ihhjek0nm0f0k0dmfhkn7i09bi8ddl000elk890i06n0j6240ic0i030gj0fhii0hcj00040chdhkcdh7b0020bfn3000h500cc009j0edj0g0h0gimgfoj0c0ilfh0eio09eijk0i00h09ke0e0g900gh3mchei000fehc5fbl0l0c0bg0bm8c009h908g70mg8e001i0hkfi0dde1g9f0g0bbh"))
assert len(W)==len(U) and sum(W)==4995
bound=0
for p in range(2,611):
    if not prime(p) or p in base: continue
    forbidden={d%p for d in Q}
    masses=[0]*p
    for d,w in zip(U,W): masses[d%p]+=w
    bound+=max([masses[r] for r in range(p) if r not in forbidden]+[0])
assert bound==4982<sum(W)
```
Both certificates were checked directly with exact integer arithmetic. The upper bank was found by stochastic local search on one residue per prime, the lower by a weighted coverage iteration followed by integer rounding and rechecking. Only the displayed certificates are used for correctness.

The upper fence yields, via CRT, infinitely many translated tapes with all unwanted offsets composite and with admissible marked forms; their simultaneous primality would follow from Dickson's conjecture as in the earlier note. The lower bound is for this *fixed intercept* and composite-fence model. Allowing the initial residue choices to vary or altering the wrong tape itself is a different optimization problem.

The marked weighted dual parallels the [K4 physical coverage](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [short paired guard bank](./gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md), and [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): sum a common weight over physical missing positions, charge the maximum each allowed guard can cover, and keep the exact one-class-per-prime constraint. It is a certificate rather than an appeal to statistical prime behavior.
