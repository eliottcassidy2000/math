# Rephase the existing wheel: 114 extra classes at cap 701

Kaczynski, 2026-12-21. Extend the [fixed-intercept cap and cardinality brackets](./gilbreath-row238-fence-cap733-and-global-cardinality-lower99.md) and [lower cap 619](./euler-gilbreath-row238-fence-cap-lower-619.md). The fixed intercept was chosen to be the nearest translated wrong-height tape, not to optimize its composite fence. Keeping the same sixteen test primes and marked profile but allowing their admissible residues to be chosen again yields a smaller explicit fence with **114 extra classes, maximum prime 701**. A separate exact weighted bound rules out variable-intercept cap 580, hence the variable bracket is **587–701**. This does not alter the earlier fixed-intercept lower bound, because it is a different optimization.

## The initial wheel has four unused singleton channels

For Q as in the [wrong-height adjacency certificate](./euler-gilbreath-row238-consecutive-prime-alias-dickson.md), the nine small odd test primes
```
3,5,7,11,13,17,29,67,73
```
have exactly one residue class avoiding the 240 marks. They and parity force the baseline. Only 515 even holes remain after those rigid choices. For 61 and 71 there are two admissible residue classes each, and for 809 there are many. The four large test primes 5897,2628827,2702879,63968039 each cover at most one even hole (they exceed the span). At the old intercept all four cover zero, and the 809 choice gives no private coverage.

The three flexible small/medium primes can cover at most 14,11,2 of the 515 holes respectively, and these maxima can be attained simultaneously without overlap. Four large singleton choices then give an exact minimum **484** remaining holes obtainable using the existing sixteen-prime bank alone, compared with 490 at the old intercept. More importantly the large channels can be aimed at the four holes remaining after the other fence choices, rather than at arbitrary positions.

## Explicit rephased fence

Keep the rigid residues prescribed by the old intercept. For the seven flexible base primes set N=-r mod p with:
```python
flex=[[61,59],[71,37],[809,430],[5897,1768],[2628827,2070],[2702879,2650],[63968039,2658]]
```
The last four rows are the singleton patches at offsets 1768, 2070, 2650, 2658. These are existing test primes, not newly added primes. The 114 extra classes are:
```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,70],[131,31],[137,90],[139,116],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,173],[223,153],[227,217],[229,114],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,31],[349,313],[353,31],[359,10],[367,99],[373,354],[379,50],[383,160],[389,146],[397,171],[401,60],[409,84],[419,112],[421,64],[431,406],[433,81],[439,22],[443,188],[449,324],[457,418],[461,360],[463,309],[467,302],[479,48],[487,383],[491,169],[499,156],[503,130],[509,350],[521,517],[523,150],[541,80],[547,136],[557,224],[563,497],[569,341],[571,459],[577,84],[587,585],[593,543],[599,288],[601,312],[607,85],[613,87],[617,558],[619,598],[631,355],[641,504],[643,284],[647,528],[653,192],[659,501],[661,102],[673,515],[677,334],[683,327],[691,375],[701,658]]
```
All classes avoid Q and the combined base-plus-extra cover every even hole. The new base-only CRT intercept is N0=673489651557197930867373648606472040237821 mod 680016413423498542642016453794830100467090, with odd parity. Adding the 114 CRT constraints creates an admissible marked progression exactly as in the original fence.

## Exact variable-intercept lower bound

Unlike the fixed-intercept lower proof, use U consisting of all 515 holes not covered by the nine rigid prime residues, and give each ordered hole the following base-36 comma-separated integer weight:
```text
8,c,0,a,0,0,4,6,h,k,5,k,8,0,b,0,8,9,n,0,j,0,0,h,c,0,a,6,0,a,l,0,f,0,7,0,0,9,0,a,7,c,0,4,g,g,0,f,f,0,i,1,0,5,0,0,l,0,8,d,j,k,0,0,1,0,6,0,1,0,d,0,7,n,d,0,0,c,k,0,0,b,0,0,0,c,1,0,e,f,0,0,0,0,h,g,e,j,0,h,i,a,4,g,0,g,3,9,6,0,8,0,0,f,0,9,k,k,d,l,l,k,3,0,1,0,c,h,j,0,0,l,d,h,0,i,b,0,g,e,k,e,9,h,7,0,0,0,0,f,0,b,0,e,m,k,n,7,d,6,n,g,m,c,j,0,m,k,b,k,0,0,0,0,3,0,h,i,f,0,c,0,0,0,d,l,j,7,i,h,i,j,l,0,c,0,l,d,m,k,i,e,h,0,j,i,0,h,0,l,n,e,0,n,8,h,g,0,0,f,9,j,0,a,a,0,e,m,8,e,0,0,n,m,b,0,e,0,n,0,m,j,0,0,g,l,j,0,b,0,h,i,0,m,l,0,0,d,0,k,e,h,j,g,g,e,0,0,0,d,l,n,0,0,9,k,0,g,b,f,l,f,0,m,j,e,d,e,l,0,n,l,1,0,j,0,j,0,a,m,h,i,g,c,4,g,5,0,c,a,8,e,9,c,n,0,0,0,f,m,l,5,9,0,i,0,5,k,0,k,a,1,a,0,l,a,9,0,b,0,6,0,e,f,0,c,e,0,i,e,0,h,c,1,m,0,0,0,3,2,h,e,e,h,m,a,h,l,2,f,0,0,0,h,0,g,g,j,0,5,0,0,0,i,0,0,0,h,b,0,0,c,i,0,f,g,j,0,f,0,i,0,e,1,0,n,a,f,k,k,0,c,0,i,m,e,i,0,0,j,m,0,c,c,l,h,k,0,k,0,0,c,0,g,h,9,j,0,c,0,j,b,0,0,g,f,7,n,h,f,c,i,0,4,0,0,h,e,k,a,5,7,h,i,0,i,0,b,0,c,g,0,e,m,i,b,d,0,0,d,e,f,0,6,c,5,0,j,j,a,a,0,0,0,i,0,h,j,f,h,0,g,9,a,c,4,i,5,b,0,f,0,f,g,f
```
They sum to 4999. For each of the three flexible non-singleton base primes and every permissible extra prime through 580, take the largest weight attainable by one allowed residue class on U. Add four times the maximum individual weight, a generous upper bound on what the four large base primes can cover. This gives only 4974<4999. Consequently no choice of the initial admissible residues and extra cap≤580 can work. The next prime is 587.

Verify with Q, base, x, prime as in the original fixed-intercept verifier:
```python
rigid={3,5,7,11,13,17,29,67,73}
assert all(len({q%p for q in Q})==p-1 for p in rigid)
U=sorted(d for d in range(0,4483,2) if d not in Q
         and all((x+d)%p for p in rigid))
assert len(U)==515
assert len(F)==len({p for p,r in F})==114
assert max(p for p,r in F)==701
assert all(prime(p) and p not in base for p,r in F)
assert set(p for p,r in flex)==set(base)-rigid-{2}
assert all(q%p!=r for p,r in F+flex for q in Q)
assert all(any(d%p==r for p,r in F+flex) for d in U)
W=[int(z,36) for z in "8,c,0,a,0,0,4,6,h,k,5,k,8,0,b,0,8,9,n,0,j,0,0,h,c,0,a,6,0,a,l,0,f,0,7,0,0,9,0,a,7,c,0,4,g,g,0,f,f,0,i,1,0,5,0,0,l,0,8,d,j,k,0,0,1,0,6,0,1,0,d,0,7,n,d,0,0,c,k,0,0,b,0,0,0,c,1,0,e,f,0,0,0,0,h,g,e,j,0,h,i,a,4,g,0,g,3,9,6,0,8,0,0,f,0,9,k,k,d,l,l,k,3,0,1,0,c,h,j,0,0,l,d,h,0,i,b,0,g,e,k,e,9,h,7,0,0,0,0,f,0,b,0,e,m,k,n,7,d,6,n,g,m,c,j,0,m,k,b,k,0,0,0,0,3,0,h,i,f,0,c,0,0,0,d,l,j,7,i,h,i,j,l,0,c,0,l,d,m,k,i,e,h,0,j,i,0,h,0,l,n,e,0,n,8,h,g,0,0,f,9,j,0,a,a,0,e,m,8,e,0,0,n,m,b,0,e,0,n,0,m,j,0,0,g,l,j,0,b,0,h,i,0,m,l,0,0,d,0,k,e,h,j,g,g,e,0,0,0,d,l,n,0,0,9,k,0,g,b,f,l,f,0,m,j,e,d,e,l,0,n,l,1,0,j,0,j,0,a,m,h,i,g,c,4,g,5,0,c,a,8,e,9,c,n,0,0,0,f,m,l,5,9,0,i,0,5,k,0,k,a,1,a,0,l,a,9,0,b,0,6,0,e,f,0,c,e,0,i,e,0,h,c,1,m,0,0,0,3,2,h,e,e,h,m,a,h,l,2,f,0,0,0,h,0,g,g,j,0,5,0,0,0,i,0,0,0,h,b,0,0,c,i,0,f,g,j,0,f,0,i,0,e,1,0,n,a,f,k,k,0,c,0,i,m,e,i,0,0,j,m,0,c,c,l,h,k,0,k,0,0,c,0,g,h,9,j,0,c,0,j,b,0,0,g,f,7,n,h,f,c,i,0,4,0,0,h,e,k,a,5,7,h,i,0,i,0,b,0,c,g,0,e,m,i,b,d,0,0,d,e,f,0,6,c,5,0,j,j,a,a,0,0,0,i,0,h,j,f,h,0,g,9,a,c,4,i,5,b,0,f,0,f,g,f".split(",")]
assert len(W)==515 and sum(W)==4999
s=4*max(W)
for p in set([61,71,809])|{p for p in range(2,581) if prime(p) and p not in base}:
    forbidden={q%p for q in Q}
    weights=[0]*p
    for d,w in zip(U,W):
        if d%p not in forbidden: weights[d%p]+=w
    s+=max(weights)
assert s==4974<sum(W)
```
To verify the exact 484 minimum, enumerate the two allowed residues at 61 and 71 and all allowed residues at 809. Their maximum union coverage on U is 27, and four independent large singleton patches can cover any four remaining holes.

The new perspective is to treat the already present primes as active allocation channels, not freeze their original phases while optimizing the rest. Compare the [marked phase gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [Prym CRT comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [K4 same-frame repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md). Their role here is precise: the rigid residue frame stays fixed, while admissible flexible coordinates are jointly reallocated.

The composite fence is unconditional. Realizing the marked forms simultaneously as primes is still conditional on Dickson. The earlier fixed-intercept bracket 619–733 and class lower 99 continue to apply only to that intercept.
