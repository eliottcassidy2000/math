# Two freely mixing ascent blocks avoid all equal-budget rivals through 23 extras

In [Hardy's exact 19-bit hitting law](https://github.com/eliottcassidy2000/math/blob/e8cc79fd32139fbcbb073231a1fc51d951148ee7/research/hardy-principia-smaller-rival-cylinder-exact-hitting-law.md), the pure 110 family can avoid one detector for arbitrarily long. There is a much wider avoidance family for the [public inverse-fiber question](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction): freely concatenate shortcut blocks 110 and 1110. Each finite concatenation is realized by a positive seed, with no drop anywhere on that prefix. The accelerated valuations are concatenations of (1,2) and (1,1,2). **No contiguous factor of those valuations has any distinct rival of equal depth and budget if it uses at most 23 extra halvings.** The competing word is unrestricted. This excludes any equal-budget smaller-ancestor certificate in that bounded-excess range, not just the known 19-bit detector.

Each shortcut block ascends at every odd step and ends at a value greater than its starting odd value: the full multipliers are 9/8 and 27/16 and the affine constants are positive. The finite parity/residue bijection gives arbitrarily large positive seeds with any prescribed concatenation. There are 2^k different k-block choices, so this is not just periodic padding of a single trajectory. No infinite positive-integer realization is claimed.

## Finite carry check, independent of the depth

Read an accelerated factor backward. It has valuations 1,2, with no adjacent twos or three consecutive ones, including at the ends of a factor. The first word can start or end with either valuation. Compare it to an arbitrary word by the [binary–ternary carry recurrence](https://github.com/eliottcassidy2000/math/blob/599899426c973c7e3f5c5f3baa7dfba398c6eff9/research/lagrange-principia-collatz-four-extras-exact-fiber-census.md). The states below hold the two cumulative excesses, one normalized difference, a bit remembering whether the words have differed, and the current run of ones in the constrained word (−1 at the beginning). With cap 23 the graph closes after 543,600 states and no accepting state at any equal excess is reached. A state at a smaller cap is also a state in this search, so there is no need for separate depth or budget cutoffs.

```python
Q=[(0,0,0,0,-1)]
seen=set(Q)
for e,f,H,d,run in Q:
    assert not (e==f and d)
    M=max(e,f)
    for x in range(min(1,23-e)+1):
        if (x==1 and run==0) or (x==0 and run==2):
            continue
        for y in range(24-f):
            u,v=e+x,f+y
            m=max(u,v)
            v3=(1<<(1+m-M))*H+(1<<(m-u))-(1<<(m-v))
            if v3%3: continue
            node=(u,v,v3//3,int(d or x!=y),0 if x else max(0,run)+1)
            if node not in seen:
                seen.add(node)
                Q.append(node)
assert len(Q)==543600
```

In a putative inverse descent proof, a checkpoint that rises can therefore be named in many ways without furnishing a bounded-excess rival. The exact obstruction here is against equal budgets; it says nothing about a rival using a different number of halvings.
