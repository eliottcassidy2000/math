# A single hole near a shore keeps the two-letter seam nearly full rank

Let D>=3h>=3 and S={0,...,D} minus {h}. Write L_2(s) for the two absolute-difference letters available starting from s in this **uniform independent menu**. The two-by-two seam support is the union of L_2(s) x L_2(s). Its Boolean rank is at least
```
D - floor((D-1)/2) + floor((D-h)/2).
```
In particular the exact rank is **D** for h=1, for every D>=3, and for h=2 with D even and D>=6. This contrasts with the [near-factor-two collapse for a central hole](https://github.com/eliottcassidy2000/math/blob/382a061fe688853107278c1a8f0695d02ba43d7a/research/gilbreath-three-letter-private-ports-and-two-letter-rank-drop.md): moving the hole near the shore can restore the entire rank without a third difference.

## A single second-letter filter

Fix b=D-h. An intermediate location capable of reading b is exactly in
```
K=[0,h-1] union [D-h,D-1].
```
Without the hole the two intervals would be [0,h] and [D-h,D]; deleting h removes also its unique partner D. The support of (a,b) among start ports is therefore (K+a) union (K-a), intersected with S.

Name every internal reflection orbit by its lesser address s<=D/2. Let t=D-s. The word O_s=(s,D) supports exactly that orbit (use O_t if the lesser address h is omitted). The singleton middle, if present, needs one cell (O_s,O_s), as does the unpaired address D-h. The two endpoint private words (D,h) and (D,D-h) give one diagonal cell each and cannot cross any other orbit selector.

For a paired internal orbit with s!=h and 2s<=D-h, instead choose two words U_s=(a,b), V_s=(c,b), where
```
(a,c)=(D-h-s,D-s)  when s<h,
(a,c)=(s,s-h)       when s>h.
```
Their supports have three properties:

1. **Named acceptance.** U_s reads at s and V_s at t. Use intermediate D-h and 0 respectively for s<h; for s>h use 0 and D-h respectively.
2. **Disjointness.** A common start would give two K sites whose separation is |a-c|=h or a+c. The first is too large inside a single interval (diameter h-1) and too small across them (minimum gap D-2h+1>h). For s<h, a+c=2D-2s-h>D-1, larger than the diameter of K. For s>h, h<a+c=2s-h<=D-2h, again in neither range.
3. **Opposite order.** U_s can only read at start ports z in [s,D-s], i.e. at orbit addresses at least s. The support of V_s lies in [0,s] union [D-s,D], i.e. at orbit addresses at most s. These bounds follow by translating the two displayed intervals of K by +/-a or +/-c and intersecting with [0,D]. For example, when s>h the surviving U intervals are [s,s+h-1] and [D-h-s,D-1-s], both inside [s,D-s] by 2s<=D-h. In that case V's low translates end at s-1 and its high translates begin at D-s. For s<h the two surviving U intervals are [D-h-s,D-s-1] and [s,s+h-1]; V's surviving intervals start at D-s or end at s-1.

## Fooling set and count

Use (O_s,U_s) and (V_s,O_s) for each such doubled orbit. They are accepted, and their cross (V_s,U_s) is missing. Two cells of opposite orientations at distinct orbits have a missing orbit-selector cross. Two cells of the same orientation at distinct orbits have a missing cross by opposite order. A singleton diagonal orbit selector has a missing cross against either orientation in any different orbit. This proves the displayed fooling bound even for *fresh* states, not just old-port merges.

The only orbits counted once instead of twice despite having two ports are the internal ones with (D-h)/2<s<D/2. Their number is floor((D-1)/2)-floor((D-h)/2); h itself lies outside this interval. For h=1 or for h=2 with even D the deficiency is zero. The native D rectangles then attain the lower bound with equality. More generally the deficiency is at most floor(h/2), which is at most D/6 in the stated shore range.

## Exact finite checks and what is open

Direct replay of the displayed fooling set checked all 84 menus with D<=23 and D>=3h. A separate exhaustive check of 2,223 native reflection pairs through D=36 also found the converse at these finite sizes: every remaining paired orbit 2s>D-h safely merges. This would make the lower bound sharp on the whole one-sided range if proved uniformly. The finite audit neither asserts that converse nor assumes it in the lower bound.

To replay: encode (a,b) by a(D+1)+b; enumerate all triples (s,x,y) over S and record the support mask of (|s-x|,|x-y|). Check each displayed accepted pair and for each two pairs check that at least one cross-mask intersection vanishes. For the merge audit, enumerate the distinct word masks containing s but not t and the distinct masks containing t but not s; the merge is safe iff all such pairs intersect.

Archive links: [single-hole hidden splits](./gilbreath-single-hole-menu-hidden-split.md) show why the much shorter one-by-one seam can still be completely rectangular; the [tournament converse archive](../05-knowledge/results/character_of_two_records_20261111/README.md) separates an orbit from its named orientation; [marked live-port banks](./fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) distinguish preserving old ports from a fresh rebuild. The fooling argument here rules out the latter as well. These are formal uniform menus, not correlated consecutive-prime gap words.
