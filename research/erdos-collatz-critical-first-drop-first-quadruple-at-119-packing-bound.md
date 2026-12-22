# Critical first-drop fibers: first quadruple at 119, and a general packing bound
2026-12-22. Exact finite threshold, persistent suffix lift, and unconditional all-depth multiplicity upper bound in the critical-ballot family.

Extends [double at 22](https://github.com/eliottcassidy2000/math/commit/72f98eae70fb6f1900d36f8b298d065825d3585e) and [triple at 62](https://github.com/eliottcassidy2000/math/commit/5eff6365d2dc5db44eb937866b61486401e9992d). The synchronized prefix tape uses the same physical bit for every arm, in contrast to independently optimizing residue clocks. Hardy's Ferrers swap-area price suggests treating the entire displacement set as a named shape.
Three fresh archive routes: [July near-AP quadruples as parallel chords in a residue circle](https://github.com/eliottcassidy2000/math/commit/f2cb7d7700b365bbd64293015e74e42245792172) (exact displacement shape, not a numerical equivalence with the proposed crossing result); [September shared sharp tetrahedral stencil](https://github.com/eliottcassidy2000/math/commit/14eba725d35707087d4c0b3b2ccd3c0a7da9cee2) (joint depth determines which independent legs can coexist); [June cut/cycle staircase with named sandpile sink](https://github.com/eliottcassidy2000/math/commit/4b8fe93e55341be90177ea493cb9775e453e230b) (common endpoint is a marked sink, not merely a residue).

## Five-bit packing for any multiplicity

All sufficiently long critical first-drop words begin at starts in R={7,15,27,31} mod32. The successive positive gaps on this periodic address set are 8,12,4,8. For q>=1 distinct starts from the same critical endpoint fiber, their span must be at least
    g(q)=32 floor((q-1)/4) + (0,4,12,20)[(q-1) mod4].
This is exact for the periodic set (not necessarily attained by a full ballot collision): choose q-1 consecutive gaps minimizing their sum. Every four gaps cost32; the minimum leftover costs are 0,4,12,20.

The exact normalized carry width from the earlier papers is
    w_h=(B_max-B_min)/3^h
       = (1/3) sum_{j=0}^{h-1} 2^(-{j log_2 3}) -1+(2/3)^h.
The endpoint equality gives start displacement = carry difference/3^h, so g(q)<=w_h is necessary. Thus the first permitted depths for multiplicity 2,3,4,5,6,7 in this packing relaxation are respectively 21,54,87,137,154,186 (exact integer comparisons of the carry sums, not float threshold tests). In particular five-arm critical fibers are impossible through 136.

The irrational rotation j log_2 3 mod1 is equidistributed (geometric sums prove the Weyl criterion). Integrating 2^(-t) on [0,1] gives 1/(2 log 2). Hence w_h=h/(6 log 2)+o(h) and g(q)=8q+O(1). Uniformly over endpoints the critical-word fiber size is at most h/(48 log 2)+o(h). This is a universal upper bound, not a matching lower growth conjecture.

## Exact first quadruple

For h<87, the five-bit span fence excludes four arms. For h=87,...,103, the only four-start displacement shape surviving R with affordable width is [0,4,12,20]. For h=104,...,119 the two additional possible profiles are [0,8,20,24] and [0,12,16,24]. The synchronized carry-window search of the triple paper extends without change from three arms to four. Complete exclusions hold for h=87,...,118. The first witness is h=119,L=189 with displacement [0,8,20,24]:
    x=7325205424429373848416657845141033369247626379875593447
    endpoint=5592164516512706182963462951894958346646188346799520835.
All four starts x,x+8,x+20,x+24 first fall below themselves at shortcut step 189, with exactly 119 odd steps. All four trajectories independently replayed using positive integer arithmetic. Their carries, with M=3^119, are
    15290558243518432270272792355135574911018456688835956738771
    10498530777079949042504312809776628138401188348735020455035
     3310489577422224200851593491738207979475285838583616029431
      914475844202982586967353719058734593166651668533147887563
in descending order as start increases. Differences from the first carry are (0,8M,20M,24M). The scan found a witness after 400,116 nodes at depth119; this is an existence result, not the count of quadruple fibers at that depth. At h118 complete exclusion required 165,672 nodes; at h117 41,290; h116 16,986; h115 5,136; h114 2,299.

The same suffix lift (delete last even, append an odd and cool to next critical length) preserves all four normalized displacements and gives a quadruple at every h>=119, with actual first drops on sufficiently large arithmetic lifts. Five-arm absence through136 follows from the packing fence, independently of the search.

## Reproduce search
Use the Python scan in the triple paper, generalized as follows:
* D is the tuple of q displacements; replace every range(3) by range(len(D)) and initial states [0]*3 with [0]*len(D), and final odd-count test accordingly.
* At depth h compute B_max-B_min exactly from the cap array. Enumerate each increasing tuple D=(0,d1,...,d_(q-1)) of multiples of4 no greater than floor(w_h); discard if no r in R has (r+d) mod32 in R for every d in D.
* For each surviving D run the same carry intersection DFS. It excludes a branch only when a strict slope fails, odds can no longer be completed, or the common shifted carry window is empty. At h119 the first two profiles suffice for existence; all profiles checked for the exclusions up to118.
* Direct witness replay:
```python
x=7325205424429373848416657845141033369247626379875593447
y=5592164516512706182963462951894958346646188346799520835
for d in (0,8,20,24):
    v=x+d; start=v; odds=0
    for t in range(1,190):
        bit=v%2; odds+=bit
        v=(3*v+1)//2 if bit else v//2
        if t<189: assert v>=start
    assert v==y and v<start and odds==119
```
The exact threshold pertains to the critical multiplier-ballot language; words rescued from an earlier contracting prefix by finite affine correction are outside the exclusion. No claim about arbitrary individual Collatz stopping times is made.

Next test: q=5, h>=137; scan the five-arm common window or improve its packing bound using a longer common-prefix residue screen.
