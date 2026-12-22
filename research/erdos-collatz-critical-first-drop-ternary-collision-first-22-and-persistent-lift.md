# Critical first-drop address collisions: exact first depth 22, then forever
2026-12-22. Finite exact census, all-depth persistence proof. Not a solution of Collatz.

Parmenides's first-drop necklace bound and Riemann's matching asymptotic concern the count of addresses, not their individual fiber multiplicities. Here is the first noninjective fiber, of displacement four. Archive splices read for this session:
* [June round-tournament open-clock necklaces](https://github.com/eliottcassidy2000/math/commit/2e0e82bdb9fc5eb2d3747bd87e36b2586c0e6744): generic cyclic body versus boundary marks, so a necklace count does not count distinct marked arithmetic reads.
* [August ballot-column Newton ratios and bronze discriminant](https://github.com/eliottcassidy2000/math/commit/327e1001a954067f9c52650c571858b9af686937): encode the boundary by allowable columns rather than scanning all binary words.
* [October increasing {2,3}-representations, Wilson repair ladders](https://github.com/eliottcassidy2000/math/commit/52d709c2ef15fe1b09e5659b98ec58d2b114715b): recover the named exponents by valuation, then propagate a repair along an exact suffix.

## 1. Structure and upper fiber bound

A critical ballot word has h odd letters, L=ceil(h log_2 3) total shortcut steps, every nonempty proper prefix slope >1 and final slope <1. For h>=2 its first two letters are 11 (10 has multiplier 3/4). It ends in 0. Write i_j (j=0,...,h-1) for the increasing zero-based positions of ones. Exactly the legal words are
    0=i_0 < i_1 < ... < i_(h-1),  i_j<=floor(j log_2 3).
Indeed at length i_j there are j preceding odds and this is the worst slope before the next odd. After the last odd the worst proper-prefix slope is at L-1, positive by definition. This is an integer staircase Ferrers board, not an approximation to ballot legality.

Put M=3^h and B=sum_j 3^(h-1-j)2^i_j. Then an endpoint residue y mod M is 2^(-L) B mod M. The carry is injective as an integer: its 2-adic valuation gives i_0, subtract that entire term and repeat. Both odd leading positions are fixed, so B is congruent to one fixed value mod 4. Consequently two distinct carries at the same endpoint differ by a nonzero multiple of 4M. The exact extreme carries are
    B_min=M-2^h,
    B_max=sum_j 3^(h-1-j) 2^floor(j log_2 3).
Both are realized by increasing exponent sequences; no further clipping is required. Thus the entire fiber size is <=1+floor((B_max-B_min)/(4M)), not merely O(h). This gives injectivity for h<=20, and a maximum of two for all h<=36, by exact integer comparison (the first span permitting three is at h=37). h=1 is trivial.

## 2. First actual collision, and all-depth lift

At h=21 only 12 carries reach B_min+4M; none have a lower partner. At h=22 exactly five pairs exist. One is
    B_hi=162145464701
    B_lo= 36621226265
    M=31381059609, L=35.
Their difference is 4M. Odd positions:
    hi: 0,1,3,4,6,7,8,11,12,14,15,17,19,20,22,23,25,26,28,29,31,33
    lo: 0,1,2,3,4,5,6,7,9,10,11,12,14,15,16,18,19,21,23,24,28,31.

At y=13911021757 the two positive starts 15231450875 and 15231450879 follow exactly these words, first falling below their respective starts at step 35, at the same y. Both first drops are genuine, not merely slope tests. For both, every proper prefix has multiplier >1 and positive affine offset; final endpoint drop remains true as y increases on the common residue ray, since the reverse slopes are >1.

More strongly: a collision with carry difference d*3^h persists at every subsequent h. Delete the final common zero. The remaining word length is L-1 with multiplier >1. Append a common odd letter then enough even letters to reach L'=ceil((h+1) log_2 3). Every proper prefix remains noncontracting and the new final slope is <1. The new carries have difference exactly 3 times the old; normalized difference d is unchanged. This proves existence of distinct first-drop address fibers for EVERY h>=22, displacement four, with infinitely many actual positive paired realizations at each depth. The first depth 22 is exact within the critical-ballot family; small-height words with an earlier slope crossing rescued by the affine term are not included in the exclusion.

## 3. Sparse census
It suffices to search only B>=B_min+4M, using the maximum remaining carry as a branch-and-bound test. From each such B, test B-4kM by successive 2-adic stripping. All real collisions must appear. Up through h=27 maximum multiplicity is two, and the number of two-element fibers equals the number of successfully decoded pairs.

| h | L | ballot words | high carry candidates | two-element fibers |
|---:|---:|---:|---:|---:|
|21|34|13,472,296|12|0|
|22|35|39,993,895|362|5|
|23|37|87,986,917|1,993|20|
|24|39|257,978,502|21,001|267|
|25|40|820,236,724|259,255|2,523|
|26|42|1,899,474,678|1,042,059|6,623|
|27|43|5,723,030,586|6,737,183|36,260|

At 27 the sparse recursion visits 26,289,339 nodes rather than enumerating 5.7 billion legal words. The 21/22 scan was independently repeated with BigInt. The 23--27 scan used exact safe integer arithmetic (all quantities <2^53); the following replay uses Python integers. Word counts use DP over length and number of odd steps.

```python
def cap(j):
    z=0
    while 2**(z+1)<3**j: z+=1
    return z

def run(h):
    M=3**h; A=[cap(j) for j in range(h)]
    W=[3**(h-j-1) for j in range(h)]
    S=[0]*(h+1)
    for j in range(h-1,-1,-1): S[j]=S[j+1]+W[j]*2**A[j]
    low=M-2**h
    if S[0]-low<4*M: return 0,0,0
    high=coll=nodes=0
    def valid(b):
        prev=-1
        for j in range(h):
            if b<=0: return False
            i=(b&-b).bit_length()-1
            if not prev<i<=A[j]: return False
            b-=W[j]*2**i; prev=i
        return b==0
    def dfs(j,prev,b):
        nonlocal high,coll,nodes
        nodes+=1
        if b+S[j]<low+4*M: return
        if j==h:
            high+=1
            d=4*M
            while b-d>=low:
                coll+=valid(b-d)
                d+=4*M
            return
        for i in range(prev+1,A[j]+1):
            dfs(j+1,i,b+W[j]*2**i)
    dfs(0,-1,0)
    return high,coll,nodes

for h in range(1,28):
    if h>=2: print(h,run(h))
```

## Next
First-drop address count is not injective eventually, even though the collisions initially form an extremely sparse fringe. The persistent displacement-four ladder gives a specific target for Fermat's wider correlated repair, and the extreme carry bound is an exact small-width tariff. Determine the first triple fiber after 36; the simple span no longer rules it out at 37. Another target is whether a positive density of these collisions belongs to a fixed finite suffix-lift family. Neither supplies uniform forward descent by itself.
