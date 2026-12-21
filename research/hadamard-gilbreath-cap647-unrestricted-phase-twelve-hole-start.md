# A twelve-hole cap-647 starting bank

For the [row-238 rephased fence](https://github.com/eliottcassidy2000/math/blob/23b17f308ff66e6ac21bedbaceab62d2b863f2fb/research/hadamard-gilbreath-row238-cap673-three-retune-barrier.md), allow every legal residue at every paid prime through 647 and at the three flexible old primes 61, 71, 809. Keep the nine rigid phases as in the pinned input. Weighted local search with restarts found a bank leaving 12 of the 515 holes, compared with the [15-hole two-bank start](https://github.com/eliottcassidy2000/math/blob/74b8fe51c0d7250f0ebd3e9bf92f1d5f592a318b/research/lagrange-gilbreath-row238-cap647-touch-optimal-four-phase-backfire.md). Four free singleton guards leave eight, so no cap bracket changes. This is an upper bound on residual holes, not an optimality claim. Search scored full coverage loss at each edited prime, rather than core touches.

```python
rows = [[19,5],[23,7],[31,30],[37,14],[41,31],[43,38],[47,35],[53,36],[59,26],[61,59],[71,37],[79,63],[83,29],[89,48],[97,46],[101,58],[103,30],[107,44],[109,22],[113,64],[127,48],[131,114],[137,90],[139,24],[149,46],[151,42],[157,42],[163,29],[167,67],[173,54],[179,23],[181,125],[191,167],[193,30],[197,56],[199,32],[211,60],[223,159],[227,212],[229,193],[233,194],[239,91],[241,42],[251,155],[257,111],[263,18],[269,152],[271,123],[277,17],[281,103],[283,92],[293,130],[307,191],[311,289],[313,4],[317,183],[331,70],[337,221],[347,31],[349,7],[353,321],[359,10],[367,203],[373,45],[379,135],[383,337],[389,23],[397,169],[401,282],[409,297],[419,160],[421,238],[431,17],[433,267],[439,24],[443,290],[449,319],[457,136],[461,360],[463,309],[467,57],[479,404],[487,172],[491,248],[499,40],[503,114],[509,319],[521,389],[523,339],[541,365],[547,519],[557,554],[563,372],[569,466],[571,156],[577,368],[587,117],[593,543],[599,533],[601,312],[607,92],[613,550],[617,101],[619,12],[631,102],[641,144],[643,520],[647,597],[809,52]]
left = [598,870,1200,1368,1702,1786,1858,2142,2406,2992,3172,3346]
# Q, x and rigid are the same as the linked note's pinned cap-691 input.
U = [u for u in range(0,4484,2) if u not in Q and all((x+u)%p for p in rigid)]
assert len(U)==515 and len({p for p,r in rows})==len(rows)
assert all(p<=647 or p==809 for p,r in rows)
assert all(q%p!=r for p,r in rows for q in Q)
assert [u for u in U if all(u%p!=r for p,r in rows)]==left
```
