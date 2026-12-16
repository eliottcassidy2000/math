# Gap cap fourteen: 253 is the admissible ceiling

Every run of actual consecutive primes whose gaps are at most 14 has **at most 253 primes**. The run from 2 through 523 contains **99** and attains the best count in a direct scan through 20,000,000; no global upper improvement to 99 is asserted. There are **66** normalized admissible extremizers of length 253, of diameters **1790 or 1800**. Dickson plus the composite-offset guard makes 253 conditionally sharp. Unlike the gap-10 extremizers, the best-length templates no longer have a common diameter.

This extends [Euclid's general cap recursion](https://github.com/eliottcassidy2000/math/blob/295936309c87ca15e80d1a4039af6e7c6bfff8dd/research/prime-run-caps-erdos-covering-and-gilbreath-cones.md) and [Kaczynski's gap-10 census](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md). Two starting wheels agree. The initial component bounds are 424 for 13# and 401 for 17#. For each, the finite exception scan over starts up through the initial bound has maximum 99. For all larger starts, all primes in an actual run exceed its cardinality, so the run is admissible.

## Replaying the census

Use the Python replay in the general cap recursion with H=14. After finding the optimum, enumerate all optimum components rather than keeping a single representative: in a second traversal, change the pruning test to strict inequality and collect normalized leaves. The following is the additional code to put inside certificate(), after the first traversal has determined best; it uses blocks, split, base, H and Q from that replay.

```python
    winners = set()
    def census(b, i):
        if len(b) < len(best):
            return
        while Q[i] <= len(b):
            p=Q[i]
            i+=1
            cnt=[0]*p
            for x in b:
                cnt[x%p]+=1
            if 0 in cnt: continue
            for r in range(p):
                if len(b)-cnt[r] < len(best): continue
                for c in split([x for x in b if x%p != r]):
                    census(c,i)
            return
        assert len(b)==len(best)
        winners.add(tuple(x-b[0] for x in b))
    for b in blocks: census(b,len(base))
    assert len(best)==253 and len(winners)==66
    assert {w[-1] for w in winners}=={1790,1800}
```

The restriction to complete admissible leaves in the second traversal does not lose extremizers. Each true extremizer lies on a branch throughout; its enclosing component at a leaf is itself admissible and therefore has at most the already determined optimum size. Equality forces it to be the whole leaf. The counts refer to ordered integer offset sets modulo translation only; no reflection quotient is taken.

One structural connection to the [fixed-seam Mondrian result](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md): the discrete choices here are which residue class is absent and which surviving interval contains the run. Once these are marked, the ambient survivor set is determined, so extremizers cannot be created by continuously varying a phase within that branch. Forgetting the interval mark and keeping only cardinalities does not justify gluing. This is an algorithmic analogy, not a complexity reduction.

For a Gilbreath cone with initial full gaps capped at 14, the resulting possible depth is at most 251 in the gap row, since depth d reads d+2 primes. Depth 252 forces a larger source gap but says nothing about whether it cancels.
