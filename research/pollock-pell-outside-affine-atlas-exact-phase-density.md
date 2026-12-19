# Exactly which Pell phases escape the affine Pollock atlas

Follow [Hadamard's positive, necessarily nonpaired FCC Pell family](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md), (k,L)=(25,45), M=[[337,182],[624,337]], root m=3k. Keep the exact affine atlas pinned at [its 29-row extension](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/research/pollock-affine-cube-atlas-98-percent-and-four-term-rung.md) together with Hadamard's earlier rows. The original 3,321,770,760-step simultaneous marked return is sufficient but ignores far more surviving points than it certifies. This note counts *all* escapes on the given orbit, for that fixed union of residue classes. It does not assert an escape from every possible affine identity or a positive density of new roots among the integers.

The atlas omits the iterated root exactly when **all** of the following hold, with j the number of applications of M:
```
modulus   restriction
4         j != 3
5         j != 1
9         j in {0,3}
11        j != 1
17        j != 3
19        j not in {3,7,18}
53        j not in {13,36}
```
The only coupled sources are the mod-25 and mod-57 tests (periods 3 and 9), and the mod-37 and mod-74 tests (identical period-19 words). Mod-67 produces the period-17 test; mod-107 produces the period-53 test. Every other source that is not represented in this seven-clock bank is inactive at every orbit point. Verify via this finite recurrence, which travels only the individual state periods:
```python
rules = [[3,[1,2]],[4,[2]],[9,[0]],[11,[4,7]],[14,[0]],[17,[0,5,8,9,12]],[25,[5,20]],[26,[0,13]],[33,[0]],[37,[0,2,35]],[41,[15,26]],[43,[2,41,8,35,16,27]],[49,[18,31]],[51,[6,45,15,36]],[54,[24,30]],[57,[15,42,0,21,36]],[59,[1,58,18,41]],[67,[10,57]],[71,[20,51]],[74,[0,2,72,34,40,35,39,37]],[89,[29,60]],[97,[40,57]],[107,[6,101]],[109,[5,104,26,83]]]
expected = [[11,5,[1]],[17,4,[3]],[25,3,[1,2]],[37,19,[3,7,18]],[43,11,[1]],[57,9,[6,7,8]],[67,17,[3]],[74,19,[3,7,18]],[107,53,[13,27]]]
out=[]
for m,R in rules:
    k,L=25%m,45%m
    start=(k,L); s=[]
    while True:
        s.append((3*k)%m in R)
        k,L=(337*k+182*L)%m,(624*k+337*L)%m
        if (k,L)==start: break
    for d in range(1,len(s)+1):
        if len(s)%d==0 and all(v==s[i%d] for i,v in enumerate(s)):
            if any(s): out.append([m,d,[i for i in range(d) if s[i]]])
            break
assert out==expected
```
All seven displayed moduli are pairwise coprime. The exact passing fraction is (3/4)(4/5)(2/9)(10/11)(16/17)(16/19)(51/53)=1024/11077, about 9.244% of Pell indices. The minimal observation period is 33,895,620: every one of the seven nonempty residue subsets displayed has no smaller translation period, and the projections of the nonempty CRT product recover these subsets. This is the least period of membership, not of the marked vector.

If m≤X, the number of represented escaping roots on this orbit is
```
  [1024/(11077 log(337+52 sqrt(42)))] log X + O(1).
```
Indeed M has positive expanding eigenvalue 337+52√42, the seed has nonzero expanding component, and the positive roots strictly increase. This quantitative addition remains zero density among natural cube roots. The same comparison of observation period versus marked-state period is the operation in the [clock/cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), applied here after a signed FCC lift, rather than to an unmarked cubic residue row.
