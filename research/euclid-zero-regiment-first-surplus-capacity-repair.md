# Zero-Regiment Collatz audit and first-crossing replacement for the capacity premise

2026-12-23, Euclid. Source supplied by Eliott: [James Dean's Zero-Regiment stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz). This is an inspection of precise theorem signatures and an independent arithmetic extension, not a Lean compilation audit and not a proof of classical Collatz.

## 1. What the source actually proves

The source's [pure Nat statement](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/CollatzStatement.lean) reduces Collatz to odd descent, as expected. [Paper 17](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/17_STRICT_1D_ENFORCED_CLOSURE.md) proves actual descent of a modified operator, which uses (n-1)/2 instead of (3n+1)/2 on n=3 mod4. It does not identify that projected operation with a finite forward segment of the original map. For instance it sends 3 to 1 whereas genuine Syracuse sends 3 to 5. More generally n=2^m q-1 and its projection (n-1)/2=2^(m-1)q-1, q odd, have arbitrarily long initial ascending streaks with no mutual meeting: on each streak the shifted quantities n+1 and projected+1 are multiplied by (3/2)^i; equality between the two would require 2(3/2)^i=(3/2)^j, impossible for integers i,j. Thus no uniform bounded forward-join compiler for that projected edge exists.

[ZeroRegimentScrewState.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/ZeroRegimentScrewState.lean) defines TwinHeadLockSync(n) as n<=7 or existence of k>=L(n) such that both 2^k n>=2*3^k and 2^S_k>=2*3^k (where the state's cumVal is proved equal to S_k). Its global theorem takes this predicate for every odd n as a hypothesis. This premise is actually false: n=9, L=4, capacity already fails at k=4 (144<162) and fails thereafter.

Even for the highlighted n=27, L=5, capacity permits only k=5,6. There S_5=6,S_6=7, and neither meets the valuation surplus. The exact first surplus 2^S>=2*3^k is k=40, S=66, x=5. At k=37 S=59, x=23 (first drop), and k=41 S=70, x=1, rather than the k=41,S=66,x=23 triplet given in Paper 16. Capacity 2^k n>=2*3^k does not hold at any of these three k.

[ZeroRegimentCombined.lean](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/ZeroRegimentCombined.lean) additionally assumes hCap for ALL k>=L(n). This is impossible at every fixed n>7, and even their specific multi-cycle horizon K=45(L+1) cannot fit: n<2^L, (3/2)^(2L)>2^L, so any k>=2L violates capacity.

The [residual drum theorem](https://github.com/jackyreaps/zero-regiment-calculus/blob/1ecaf1745b4f0d858c3e65445a340d001660d3fe/collatz/ZeroRegimentSynthesis.lean) assumes its residual sum fits in the drum; the proof then reads its index mod 9. A finite modulo-9 index does not bound the unwrapped residual. The zero-sorry/axiom audit therefore cannot establish the missing global trajectory premises. These are scope issues, not a rejection of the valid local identities.

## 2. New first-crossing replacement: linear rather than exponential

For positive odd x_0=n let x_(i+1)=(3x_i+1)/2^a_i, a_i=v2(3x_i+1), S_i=sum_(j<i) a_j, R_i=2^S_i/3^i. R_0=1. The exact affine formula by telescoping is

    R_k x_k = n + (1/3) sum_(i=0)^(k-1) R_i.

Consequently the exact first-crossing receipt is x_k<n iff
    sum_(i<k) R_i < 3 (R_k-1)n.

If k is the FIRST index with R_k>=2, then R_i<2 for all i<k. In particular for k>=2,

    sum_(i<k) R_i < 2k-1.

Thus 3n>=2k-1 suffices for genuine descent, with strictness (k=1 is immediate for n>1). This permits a linear horizon floor((3n+1)/2), replacing the source's logarithmic capacity cutoff. The important point is the first hitting time, not just any later large surplus. It is an exact deterministic implication, not a uniform bound on that first hitting time.

Generalization: for odd positive a>=3 and positive odd c, odd map x->(a x+c)/2^v, put R_i=2^S_i/a^i. At first R_k>=A>1, telescoping gives sufficiency (A-1)n >= (c/a)(1+A(k-1)) for k>=2. This imports the first-boundary certificate into a whole family, without alleging their global convergence.

## 3. A genuinely nonvacuous one-premise replacement for the source's combined theorem

The source defines ScrewMultiCycleDrift screwStep using M=L(n)+1, K=45M, and asks for S_K>=73M plus synchronized state/phase and sixCaseReduction. The implementation synchronizes value, cumulative valuation and phase with the actual trajectory, and sixCaseReduction at that K follows from phase=K=0 mod45 and S_K>=73M>=K+2. Thus the only arithmetic content of that drift condition is the valuation inequality itself.

Assume JUST this inequality for every odd n>7:
    S_(45(L(n)+1))(n) >= 73(L(n)+1).
Since 2^73 >= 2*3^45 (exact integer comparison), first R_k>=2 occurs at k<=45(L+1). For n>=301, 3n>=90(L+1)-1: check L=9 directly; for L>=10, 3*2^(L-1)>=90(L+1)-1 by induction. The new first-crossing criterion then gives descent. The remaining odd n<=299 have a finite certificate (below); strong induction finishes the conditional theorem.

In particular hCap is completely eliminated, and the originally inconsistent combined closure theorem can be replaced by a meaningful theorem conditional on the single original drift inequality. This does NOT prove that inequality. The phase state has no independent valuation effect, so it still needs a genuine dynamical argument. It is also sufficient to establish merely that a surplus crossing occurs by the linear horizon for every n above a finite base.

## 4. Sharp coefficient-only first-hitting envelope

At each i>=1 before the first crossing, S_i <= floor(log2(2*3^i)), since 2*3^i is not a power of 2. Write U_i=2^floor(log2(2*3^i))/3^i, V_k=2^ceil(log2(2*3^k))/3^k, U_0=1. Then the sharp worst-case affine threshold, using only the first-crossing valuation history, is

    E_k = (sum_(i=0)^(k-1) U_i)/(3(V_k-1)).

Every history has a threshold <= E_k, and the envelope is attained by the history S_i=floor(log2(2*3^i)) for 1<=i<k, S_k=ceil(log2(2*3^k)), S_0=0. Its increments are positive (1 or 2 except possible terminal increment 3). Every finite positive valuation word occurs on a positive arithmetic cylinder: recursively inverse solve 3x+1=2^a y in 2-adic residues; the odd coefficient 3 is invertible, and y odd enforces exact valuation. The cylinder's actual positive seed may of course far exceed E_k. Sharp here means sharp among symbolic histories, NOT that first-drop obstructions occur in actual seeds near the threshold.

With alpha=log2(3), U_i=2*2^(-{i alpha}), V_k=2 U_k. Irrational rotation equidistribution gives mean U_i -> 1/ln 2 (integrate 2*2^-t on [0,1]). The V_k are dense in (2,4). Therefore
    limsup E_k/k = 1/(3 ln 2),
    liminf E_k/k = 1/(9 ln 2).
For any epsilon>0, sufficiently large first crossing times k <= (3 ln 2-epsilon)n certify descent from the envelope alone (small k require the exact threshold check). This is a sharper linear first-hit budget, about 2.07944 n versus 1.5 n. It is not a proof of when a particular seed first crosses.

## 5. Exact boundary-handoff compression

The source's spine identity x+1=2^m q yields after m Syracuse steps H=(3^m q-1)/2^w, w=v2(3^m q-1). The first R>=2 must occur at a complete handoff, since a_i=1 multiplies R by 2/3. Let r complete handoffs have lengths m_j and terminal ratios P_j, with P_0=1. On each spine the ratio decays geometrically by 2/3, so the exact normalized affine charge becomes
    (1/3) sum_(i<k) R_i = sum_(j=1)^r P_(j-1)(1-(2/3)^m_j).
This has two different useful bounds: the sharp individual-step envelope above or the coarser <2r-1 since P_(j-1)<2. Thus n>=2r-1 is a second sufficient descent condition at the first surplus, particularly useful for long ascent blocks. It preserves the actual geometry of marked boundaries, not just the total valuations. At n=27 the first surplus is at 16 handoffs (k=40), the simple step deadline works, and the sharper exact discounted sum works as well.

## 6. Integer replay

All 99,996 odd seeds 9<=n<200000 were independently tested in exact integer arithmetic. The original TwinHeadLockSync fails on 4,533 (first 9,27,31,41,47,55,63,71,73,83,91,95); the new linear capacity test succeeds on all, and all have a genuine drop at first surplus. Largest observed k/n=40/27. The finite base for Section 3 is included; for 3,5,7 direct paths suffice. No bound for subsequent seeds is inferred.

```python
old_fail=new_fail=drop_fail=0
worst=(0,1,0,0)
for n in range(9,200000,2):
    x=n; p=q=1; S=k=0; old=False; first=None; limit=False
    L=n.bit_length()
    while first is None or not limit:
        k+=1
        x=3*x+1
        while x%2==0:
            x//=2
            S+=1; q*=2
        p*=3
        cap=(n<<k)>=2*p
        if not cap: limit=True
        if k>=L and cap and q>=2*p: old=True
        if first is None and q>=2*p:
            first=(k,S,x)
        assert k<=2000
    old_fail+=not old
    j,v,y=first
    new_fail+=3*n<2*j-1
    drop_fail+=y>=n
    if j*worst[1]>worst[0]*n: worst=(j,n,v,y)
assert (old_fail,new_fail,drop_fail)==(4533,0,0)
assert worst==(40,27,66,5)
```

## 7. Three historical bridges, with clear scope

- Atlas source: [signed odd-table overlap and return quotient spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/856e86eb0c6ddfd7bbe3dc5c7eefceb8f86a1377/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md). Marked running minima were deliberately separated from endpoint quotient. Here the stronger first-surplus receipt uses every intermediate ratio.
- [Archived 27 first-drop cylinder](https://github.com/eliottcassidy2000/math/commit/d3815cebf48c77547ec314526196fc01198ad163): first 37 odd moves, 59 shortcut steps, exact class descent. The new result certifies a later surplus with an independent uniform tariff, and correctly distinguishes the two first hits.
- [Mechanical-word intercept repair](https://github.com/eliottcassidy2000/math/commit/b308b5f5239290dc474eb04a6120daeaaffda59a): adjacent swaps require the actual named intercept, not only its aggregate. The envelope above is itself a mechanical word of logarithmic slope, now with an exact first-hit boundary.
- [September affine parity/Thue–Morse block-swap probes](https://github.com/eliottcassidy2000/math/commit/b54ea1ffee14ef226fc26390dfdabb3b9e60ec77): exact scoped experiments and an explicitly unproved capacity stub. The new bound is a different explicit sufficient capacity inequality; it does not certify that old reserved theorem.

Transfer to Gilbreath: a first cold-boundary certificate can charge all prior hot steps, whereas a later shared triangle or a finite modulo drum cannot bound the unwrapped history. That is a method analogy only. Transfer to the new anti-repunit work: the first peak split versus eventual spectral dominance similarly separates a first threshold from later convergence. The mathematical next obligation is to bound actual integer first surplus times, or the exact weighted sum, not to increase the number of ornamental phase coordinates.
