# Cycle 075 — carousel insertion path-cover polynomial: two highest coefficients

Manifest 000075 title only, independent tournament combinatorics. Roots: [seven-port path-cover difference](https://github.com/eliottcassidy2000/math/commit/c69fdcdb7905dc484d4a40e64916d01a1b01706b), [cyclic three-shore prime pairs](https://github.com/eliottcassidy2000/math/commit/1651be08b7fade0c385a9d17730f22df3629860e), [directed-list score Ferrers extrema](https://github.com/eliottcassidy2000/math/commit/7d6d475be4ec028606f988f997c736b12ab6cd51). Extends peer carousel homology discussions along the Hamiltonian path axis rather than the Betti axis.

Take outer carousel C_(2m+1), inflate vertex0 by arbitrary nonempty tournament G, leave remaining 2m sites singleton. Let F_r(G) be the number of ordered lists of r nonempty directed paths that partition the vertices of G. Then H(T)=sum_{r=1}^{m+1} c_(m,r) F_r(G), where c counts macro-path words using r giant symbols and all named singletons once, with giant symbols nonadjacent. The highest two coefficients are EXACT:
     c_(m,m+1)=m!,
     c_(m,m)=(m-1)![2^m(m-1)^2+m²+3m-1].
In particular second/top ratio is asymptotic m*2^m, revealing a nonuniform information/magnitude boundary even before choosing G.

Proof. Let A_i=site i, B_j=site m+j; G beats A, B beats G. The A and B shores are transitive in ascending order, and A_i beats B_j iff j<=i. An internal gap between consecutive G symbols needs at least two singleton sites, starting A and ending B. Thus r<=m+1; at equality all interior gaps are pairs A_i,B_i (the sole perfect matching of the triangular Ferrers board), no prefix/suffix, and their arbitrary order gives m!.

For r=m there are m-1 internal gaps, leaving exactly two singleton sites beyond minimal pairs. Partial matching of m-1 pairs omits one A_a and one B_b. Such matching exists iff a<=b; number M(a,b)=1 if a=b, else 2^(b-a-1): for rows a+1,...,b-1 there are exactly two available lower columns, all other rows forced. Classify all possible positions of the two excess sites:
- one prefix B_b and one suffix A_a: one choice per partial matching;
- prefix of length2 OR suffix length2: one A→B pair, necessarily part of the sole perfect matching, contributes 2m choices after factoring (m-1)!;
- one spare prefix or suffix, other spare in an internal gap: choose insertion of A_a before a matched A_i (m-a choices), or B_b after a matched B_j (b-1 choices);
- both internal, inserted at ends of matched pairs: (m-a)(b-1) choices, either same gap AA BB or two length3 gaps;
- both in a single alternating ABAB gap: two pairs of the sole perfect matching, decreasing pair labels across middle B→A, binom(m,2) choices.
All internal gap orders contribute (m-1)!. The cases are disjoint and exhaustive by endpoints and number of spare sites. Thus c_(m,m)/(m-1)! = 2m+binom(m,2)+ S_m where S_m=sum_{a<=b} b(m-a+1) M(a,b).
Finite sum identity S_m=2^m(m-1)^2+(m²+3m-2)/2 follows e.g. set h=b-a,c=m-b and sum products (a+h)(c+h+1) with weight W_h=1 at h0,2^(h-1) else. Its generating series is xW/(1-x)^4+2x(xW')/(1-x)^3+x(x(xW')')/(1-x)^2 with W=(1-x)/(1-2x); partial fraction gives stated expression. Combining yields formula.

Exact subset DP: state (set S of singletons already used,last v,number r of G occurrences). Start with any singleton, optionally initial G iff first in A. Append next w if v→w directly, or insert G iff v in B,w in A (both choices counted independently). At end optionally final G iff last in B. For m1..7 computed full coefficient rows:
 m1 [3,1]
 m2 [15,13,2]
 m3 [175,227,98,6]
 m4 [3267,5835,4212,1026,24]
 m5 [93027,210321,214460,95340,13224,120]
 m6 [3711175,10196881,13518494,8881188,2558808,198360,720]
 m7 [198464295,641829287,1049963358,920102466,412945656,78692760,3367440,5040].
Highest two match every case. c_(m,1) is H(C_(2m+1)) and matches known 3,15,175,3267,... . Ordered path-cover records, not arbitrary Hamilton counts in an interval. This gives a structured family of exact Chan-Pak construction operators with a sharp factorial head, not proof of full eventual odd spectrum.
