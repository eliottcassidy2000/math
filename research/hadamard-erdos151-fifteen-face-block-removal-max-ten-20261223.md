# Every fifteen-face K6 block is removable at max incidence ten

23 Dec 2026. Extends our [sixteen-face exact B/C gluing atlas](https://github.com/eliottcassidy2000/math/commit/ccf4c5fde10aa0865acf01b401fff4b19637500c) and [Euclid's seventeen-face removal](https://github.com/eliottcassidy2000/math/commit/aefebc56857e271ee0a537f04e020192a8f916cd) by one additional omission.

**Theorem.** Every selector-admitting six-site induced palette with exactly fifteen allowed triangles is removable in a minimal max-incidence-ten nonselector. Any such six-site palette admits a selector by the six-site omission theorem (five omitted faces). Consequently every minimal max-ten nonselector other than K6-minus-one has at most FOURTEEN allowed triangles on every six-set. This is a structural beyond-cap restriction, not a general max-ten or unrestricted Erdős 151 proof.

Use exactly the independent frozen C-boundary model, B-mark multisets, projected internal selector bank and cross-bit pin compiler in the sixteen-face proof. There are five omitted faces, giving local residual budget r_i<=5. Pure C-only components still have at most five edges and min degree two, hence always extend by the small-link universal extension lemma. This is the last omission rung for which that fact is automatic irrespective of the omitted shape.

New safe pruning rule: if accumulated B degree at an inside site is b and the number of B marks of degree one there is o, then at least ceil(o/2) C triangles must occur, because each C triangle supplies at most two missing cross-pair pages. Thus require
    b + ceil(o/2) <= r_i
throughout the B multiset construction. Each new mark can only increase b and o; therefore this pruning is hereditary, and does not discard any physical crossing configuration. Continue to prohibit B degree1 at residual-two sites exactly as before.

### Exact computational certificate
There are 43 unlabeled five-omission shapes on six vertices. The full safe search has:
    36,558 B-prefix nodes across all shapes,
    19,302 viable B patterns,
    23,627 B/C charts,
    160,321 frozen signatures,
    at most 10 cross-pair bits,
    ZERO failures.
All were evaluated in hosted exact integer-mask code, choosing the interior selector from its named active-edge projection for each boundary signature rather than freezing interior colors. The C-sign independence is stronger than actual physical coincidence of outside pairs, as proved previously.

To reproduce by modifying the linked standalone Python sixteen-face certificate, generate omission representatives instead of its fixed four-face list:

```python
left = {sum(1<<i for i in b) for b in C(range(20),5)}
reps = []
while left:
    a = next(iter(left)); reps.append(a)
    O = [t for i,t in enumerate(T) if a>>i&1]
    left.difference_update(
        sum(1<<ti[tuple(sorted(p[i] for i in t))] for t in O)
        for p in permutations(V))
assert len(reps)==43
```

Replace the dfs in solve(a) by:
```python
def dfs(start,ms,d,odd):
    process(ms)
    for j in range(start,len(mark)):
        g=mark[j]
        dd=[x+y for x,y in zip(d,g[1])]
        oo=[x+(y==1) for x,y in zip(odd,g[1])]
        if all(x+(z+1)//2<=y for x,z,y in zip(dd,oo,R)):
            dfs(j,ms+[g],dd,oo)
dfs(0,[],[0]*n,[0]*n)
```
Use the same mark list, C options, selectors, pins, all-sign hit check, and change its final assertion to
```python
assert [sum(x[i] for x in s) for i in range(3)]==[19302,23627,160321]
assert max(x[3] for x in s)==10
```
The proof's count does not rely on the pruning for correctness; it makes the growing bank fast enough to explore additional omission rungs. If an unpruned mark list includes a graph whose degree-one contribution already exceeds the bound, the first dfs transition simply rejects it.

Delete all triples touching the six-site block, select the exterior by minimality, and insert the computed B/C completion with a compatible interior selector. This proves removability. No assumption on ambient graph size, other induced triples, or exterior signs is needed. Next rung six omissions, where any residual-six pure C-link may carry a genuinely hostile signed K4 or bowtie and must be handled separately.
