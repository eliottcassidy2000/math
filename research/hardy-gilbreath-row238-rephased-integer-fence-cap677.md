# A rephased integer row-238 fence at prime cap 677

The [exact fractional barriers](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/gilbreath-row238-prime-fence-exact-fractional-thresholds.md) place the rephased lower endpoints at 599 for prime cap and 96 for number of added primes. The [Heraclitus](https://github.com/eliottcassidy2000/math/commit/8e60b17f5f2a326647bfd643ba6f573c099a89ae) and [Euclid](https://github.com/eliottcassidy2000/math/commit/bf3a69aab901112b13ff484b4ad2fdd1efae77cf) constructions attain 683 with 112 added primes. The following one-residue-per-prime integer fence improves both: **111 new primes with maximum 677**. So the corresponding brackets are **601–677** (using [Euler’s integer exclusion at 599](https://github.com/eliottcassidy2000/math/commit/273ec634fc91d64be22454fd64e915b0457f5148)) and **96–111**. This does not change the fixed-intercept bracket.

Use Q, base, x, rigid and prime from the [pinned cap-691 note](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md). A pair (p,r) puts the intercept in −r mod p. The flexible old residue at 809 changes to 257. The four private leftover holes 558, 2062, 3600, 4408 are assigned to the four old large primes, which are not charged as new primes. Exact replay:
```python
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,117],[131,31],[137,90],[139,124],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,173],[223,153],[227,217],[229,183],[233,104],[239,118],[241,43],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,31],[349,313],[353,31],[359,188],[367,99],[373,354],[379,50],[383,160],[389,146],[397,10],[401,60],[409,84],[419,160],[421,235],[431,406],[433,81],[439,129],[443,188],[449,324],[457,136],[461,439],[463,309],[467,193],[479,22],[487,27],[491,206],[499,156],[503,130],[509,212],[521,517],[523,150],[541,192],[547,51],[557,430],[563,107],[569,70],[571,263],[577,144],[587,575],[593,543],[599,288],[601,312],[607,85],[613,87],[617,41],[619,105],[631,279],[641,86],[643,284],[647,68],[653,477],[659,501],[661,102],[673,418],[677,360]]
flex=[[61,59],[71,37],[809,257],[5897,558],[2628827,2062],[2702879,3600],[63968039,4408]]
U={d for d in range(0,4483,2) if d not in Q
   and all((x+d)%p for p in rigid)}
assert len(Q)==240 and len(U)==515
assert len(F)==111 and max(p for p,r in F)==677
assert len({p for p,r in F+flex})==len(F+flex)
assert all(prime(p) and p not in base for p,r in F)
assert {p for p,r in flex}==base-set(rigid)-{2}
assert all(0<=r<p and all(q%p!=r for q in Q) for p,r in F+flex)
assert {u for u in U if all(u%p!=r for p,r in F+flex[:3])}=={558,2062,3600,4408}
assert all(any(u%p==r for p,r in F+flex) for u in U)
# Also check the positive CRT witness against the unreduced interval.
v=0
P=1
for p,s in [(2,1)]+[(p,x%p) for p in rigid]+[(p,(-r)%p) for p,r in F+flex]:
    v+=P*((s-v)*pow(P,-1,p)%p)
    P*=p
assert 0<v<P and len(str(v))==311 and len(str(P))==312
assert v>max(base|{p for p,r in F})
ps=base|{p for p,r in F}
assert all(all((v+q)%p for p in ps) for q in Q)
assert all(any((v+d)%p==0 for p in ps) for d in range(4483) if d not in Q)
```
Weighted residue switching supplied the list; none of the certificate depends on the search. The CRT class forces interlopers composite on this finite interval and keeps the marked sites admissible. It does **not** make all 240 marked sites prime or prove Gilbreath's conjecture.
