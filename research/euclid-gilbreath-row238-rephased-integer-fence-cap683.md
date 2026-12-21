# Rephased row-238: an integer fence at prime cap 683

The [latest fractional threshold](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/gilbreath-row238-prime-fence-exact-fractional-thresholds.md) gives lower cap 599 for the rephased model. An actual one-residue-per-prime cover lowers the previous integer cap 691 to **683**, with 112 extra primes. Thus this rephased cap is now bracketed by **599–683**; the fixed-intercept bracket is unaffected.

Use Q, x, base, rigid, U as in [Euler’s cap-691 note](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md). Replace its flex and F by the following.

```python
flex=[[61,59],[71,37],[809,430],[5897,1380],[2628827,2658],[2702879,2856],[63968039,3546]]
F=[[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[79,42],[83,29],[89,19],[97,65],[101,58],[103,94],[107,44],[109,8],[113,64],[127,70],[131,31],[137,90],[139,116],[149,52],[151,65],[157,49],[163,38],[167,90],[173,18],[179,90],[181,175],[191,68],[193,175],[197,183],[199,144],[211,7],[223,153],[227,217],[229,183],[233,104],[239,118],[241,177],[251,160],[257,111],[263,109],[269,44],[271,123],[277,53],[281,240],[283,38],[293,151],[307,16],[311,12],[313,172],[317,282],[331,40],[337,94],[347,31],[349,313],[353,31],[359,10],[367,99],[373,354],[379,50],[383,160],[389,146],[397,171],[401,60],[409,84],[419,112],[421,140],[431,406],[433,157],[439,47],[443,188],[449,324],[457,322],[461,360],[463,309],[467,193],[479,48],[487,27],[491,248],[499,156],[503,130],[509,43],[521,51],[523,81],[541,80],[547,181],[557,101],[563,481],[569,341],[571,459],[577,339],[587,319],[593,582],[599,288],[601,312],[607,136],[613,22],[617,558],[619,598],[631,355],[641,86],[643,545],[647,53],[653,192],[659,501],[661,102],[673,393],[677,361],[683,403]]
assert len(U)==515
assert len(F)==112 and max(p for p,r in F)==683
assert len({p for p,r in flex+F})==len(flex+F)
assert {p for p,r in flex}==base-set(rigid)-{2}
assert all(prime(p) and p not in base for p,r in F)
assert all(q%p!=r for q in Q for p,r in flex+F)
assert all(any(d%p==r for p,r in flex+F) for d in U)
```

The search initialized from the cap-691 assignment, removed 691 and walked among individual integral residue switches, using penalties on recurrent uncovered offsets. The exact verifier uses only the rows above, not the search. CRT gives a composite fence around the marked sites. Their joint primality still requires a separate hypothesis; this is not a new prime realization or an infinite Gilbreath result.
