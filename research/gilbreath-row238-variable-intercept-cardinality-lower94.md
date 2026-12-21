# Rephased adjacency fence needs at least 94 new classes, even without a cap

Kaczynski, 2026-12-21. Combine the [variable-intercept rephasing](./gilbreath-row238-variable-intercept-fence-cap587-701.md), [Euler's cap-691 bank](./euler-gilbreath-row238-variable-intercept-fence-cap691.md), and the [fixed-intercept cardinality dual](./gilbreath-row238-fence-cap733-and-global-cardinality-lower99.md). The variable problem has its own rigorous cardinality bracket **94–113**, plus prime-cap bracket 587–691. The lower bound allows every admissible phase of the seven flexible old tests and arbitrary additional prime size.

Use U consisting of the 515 even holes remaining after the unique rigid residue choices at 3,5,7,11,13,17,29,67,73, with odd initial site. Give ordered U the weights (comma-separated base-36 integers):
```text
4s,4s,3t,3y,0,0,1y,45,9t,9v,49,al,4w,0,44,0,42,4o,91,0,8r,0,0,9l,6v,2,4c,4m,0,4u,8q,0,89,0,53,0,18,6c,1o,5i,2d,69,23,42,7q,a4,0,6j,8y,80,9k,0,0,40,0,0,6e,0,4s,5d,9i,9e,0,2m,22,3l,3b,0,2,18,8j,0,1s,ak,7f,0,0,7d,8l,0,0,74,57,1,0,51,3k,35,88,79,s,0,8,0,88,8k,74,8b,0,a6,8h,4q,3v,7q,0,95,f,4y,3v,0,59,3q,0,7x,1j,4z,b1,9n,6s,ak,at,b6,29,0,13,2,6w,ab,al,0,h,90,6z,9k,59,9f,51,6l,7m,8q,a1,7g,4p,8b,6p,0,0,14,4p,96,0,5o,0,60,b8,al,b0,4s,5h,59,bk,7z,9t,60,91,j,b1,9f,5b,a8,3r,0,0,0,3t,0,8c,9q,a6,4p,6d,0,0,0,7h,ax,an,57,96,8e,9f,9s,8w,0,60,1,ak,84,av,am,6j,6t,8t,0,b2,93,0,7v,ab,b6,am,5g,8q,bj,4m,97,6l,0,0,8i,51,ai,0,4s,7g,1,7b,a8,2d,6z,0,2w,ao,b0,7m,0,89,0,9x,3d,ah,9e,0,3i,93,b3,ap,0,3i,1d,a6,aw,0,ao,am,0,2h,50,1,av,96,9j,a1,8e,6r,8n,0,0,0,8a,at,bf,o,0,44,ai,4p,6f,5d,8h,af,91,a,a5,9y,84,6e,80,b6,0,af,b1,3r,0,ac,0,at,17,50,ay,9c,a1,8l,9i,42,a8,3b,5s,7b,5z,7k,55,46,5i,ax,0,4a,0,7k,bh,9w,5a,4g,0,a5,0,2w,ak,4a,9k,3m,30,4h,5j,9w,5w,68,0,6o,0,51,0,7y,6f,t,6l,8v,0,b5,76,0,82,6p,6k,ad,3j,0,16,1z,1z,72,7n,6d,87,a5,81,6m,8n,2w,7t,0,0,0,6p,0,6w,7o,9h,0,24,49,0,3d,9p,0,0,13,71,6c,18,0,6j,a2,1q,8j,89,a7,0,7w,1k,8s,0,7c,2l,0,a0,7d,86,b2,ao,46,6b,0,9w,ax,93,ag,0,2,8d,aj,1,6a,5l,au,7y,am,6,6w,0,0,76,6a,6l,8d,9j,a2,0,71,4g,b4,6f,0,0,7j,8a,30,ad,7d,7d,6z,a4,0,2f,0,0,8b,8w,91,5g,3q,5p,67,9a,0,7h,0,6a,0,7p,59,4a,7y,as,9u,65,6d,0,0,7a,75,8k,0,2u,7t,29,10,a0,7y,5g,6p,56,0,0,a0,0,7z,95,7s,6d,0,9w,3d,6e,66,1v,6v,3c,4s,0,7n,0,63,4j,6q
```
Their total is 99996. Allow every flexible prime 61,71,809 its individually best admissible residue class, and the four large existing primes an arbitrary singleton of maximum weight. The total allowance for those seven existing tests is 5453. For every additional prime ≤2241 compute its best admissible class weight; larger primes can hit at most one even offset, so allow arbitrary singleton classes of maximal weight. The 93 largest extra capacities sum to 94367. Thus the absolute maximum obtainable work of all old flexible tests plus 93 new tests is
```
5453 + 94367 = 99820 < 99996.
```
This is an exact integer inequality, proving the lower bound independent of the maximum extra prime. The upper bound 113 is Euler's explicit certificate.

Reproduce from Q, base, x, prime in the cap-691 verifier:
```python
rigid={3,5,7,11,13,17,29,67,73}
U=sorted(d for d in range(0,4483,2) if d not in Q
         and all((x+d)%p for p in rigid))
W=[int(z,36) for z in "4s,4s,3t,3y,0,0,1y,45,9t,9v,49,al,4w,0,44,0,42,4o,91,0,8r,0,0,9l,6v,2,4c,4m,0,4u,8q,0,89,0,53,0,18,6c,1o,5i,2d,69,23,42,7q,a4,0,6j,8y,80,9k,0,0,40,0,0,6e,0,4s,5d,9i,9e,0,2m,22,3l,3b,0,2,18,8j,0,1s,ak,7f,0,0,7d,8l,0,0,74,57,1,0,51,3k,35,88,79,s,0,8,0,88,8k,74,8b,0,a6,8h,4q,3v,7q,0,95,f,4y,3v,0,59,3q,0,7x,1j,4z,b1,9n,6s,ak,at,b6,29,0,13,2,6w,ab,al,0,h,90,6z,9k,59,9f,51,6l,7m,8q,a1,7g,4p,8b,6p,0,0,14,4p,96,0,5o,0,60,b8,al,b0,4s,5h,59,bk,7z,9t,60,91,j,b1,9f,5b,a8,3r,0,0,0,3t,0,8c,9q,a6,4p,6d,0,0,0,7h,ax,an,57,96,8e,9f,9s,8w,0,60,1,ak,84,av,am,6j,6t,8t,0,b2,93,0,7v,ab,b6,am,5g,8q,bj,4m,97,6l,0,0,8i,51,ai,0,4s,7g,1,7b,a8,2d,6z,0,2w,ao,b0,7m,0,89,0,9x,3d,ah,9e,0,3i,93,b3,ap,0,3i,1d,a6,aw,0,ao,am,0,2h,50,1,av,96,9j,a1,8e,6r,8n,0,0,0,8a,at,bf,o,0,44,ai,4p,6f,5d,8h,af,91,a,a5,9y,84,6e,80,b6,0,af,b1,3r,0,ac,0,at,17,50,ay,9c,a1,8l,9i,42,a8,3b,5s,7b,5z,7k,55,46,5i,ax,0,4a,0,7k,bh,9w,5a,4g,0,a5,0,2w,ak,4a,9k,3m,30,4h,5j,9w,5w,68,0,6o,0,51,0,7y,6f,t,6l,8v,0,b5,76,0,82,6p,6k,ad,3j,0,16,1z,1z,72,7n,6d,87,a5,81,6m,8n,2w,7t,0,0,0,6p,0,6w,7o,9h,0,24,49,0,3d,9p,0,0,13,71,6c,18,0,6j,a2,1q,8j,89,a7,0,7w,1k,8s,0,7c,2l,0,a0,7d,86,b2,ao,46,6b,0,9w,ax,93,ag,0,2,8d,aj,1,6a,5l,au,7y,am,6,6w,0,0,76,6a,6l,8d,9j,a2,0,71,4g,b4,6f,0,0,7j,8a,30,ad,7d,7d,6z,a4,0,2f,0,0,8b,8w,91,5g,3q,5p,67,9a,0,7h,0,6a,0,7p,59,4a,7y,as,9u,65,6d,0,0,7a,75,8k,0,2u,7t,29,10,a0,7y,5g,6p,56,0,0,a0,0,7z,95,7s,6d,0,9w,3d,6e,66,1v,6v,3c,4s,0,7n,0,63,4j,6q".split(",")]
assert len(U)==len(W)==515 and sum(W)==99996
def cap(p):
    forbidden={q%p for q in Q}
    mass=[0]*p
    for d,w in zip(U,W):
        if d%p not in forbidden: mass[d%p]+=w
    return max(mass)
fixed=4*max(W)+sum(cap(p) for p in [61,71,809])
assert fixed==5453
other=[cap(p) for p in range(2,2242) if prime(p) and p not in base]
other += [max(W)]*93
assert sum(sorted(other,reverse=True)[:93])==94367
assert fixed+sum(sorted(other,reverse=True)[:93])<sum(W)
```
The common-frame dual charges the old and new banks against the same holes, not against separate favorable intercepts. This is exactly why the [Prym comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), [weighted K4 repairs](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) provide useful transfer language. This is the finite composite-fence problem only; the conditional consecutive-prime realization still requires Dickson.
