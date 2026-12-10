# The typical Ferrers diagonal response has a parity-dependent central core

[Euler’s one-hot decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796943028408969) says a seam row is constant, or has exactly one favored nonzero diagonal value. The two central sites of an even board have an exact joint law. Their activation is almost entirely paired at large field size, whereas on an odd board the single middle site is almost always active.

Use a random strictly upper tile over F_Q, with Q>2, and regard the mean completion kernel count as a function of its prescribed nonzero diagonal. “Active” means its dependence on a site is nonconstant. Take size n→∞ at fixed Q, then let Q grow through prime powers if desired.

* Even n=2m: condition on nullity h of the m×m central cut. Its two middle sites are independently active with limiting probability
      p_h=(1−Q^(−h))(1−1/Q)Q^(1−h).
  When active, their favored nonzero colors are independent uniform, and each contributes the same coefficient Q^h in the correction normalized by reference exponent m. At large Q, the entire response is constant with probability 1−1/Q+O(Q^(−2)); with probability 1/Q+O(Q^(−2)) it depends on **both** middle sites and no others.
* Odd n=2m−1: condition on nullity d of the (m−1)×(m−1) block skipping the middle site. That site's limiting activation chance is (1−1/Q)Q^(−2d); its favored color is uniform and its coefficient is Q^(1+d). At large Q only that site is active with probability 1−2/Q+O(Q^(−2)), and any exterior activity has probability O(Q^(−2)).

These are marked-tile laws. The diagonal function is taken on nonzero colors, which is why Q=2 is excluded from a nontrivial activity claim.

## One site and the exterior tail

At site j put B=U_[1,j−1]×[j+1,n], u=U_[1,j−1],j and v=U_j,[j+1,n]. The witness equation for a variable diagonal c is Bx=u, vx=c, with an immaterial sign on the prescribed equations. If u is not in the image then nothing passes. If u is in the image and v is outside the row span then every c passes. Otherwise one c passes, and it defines a nonconstant term precisely when it is nonzero. Given rank r of B, the probability of activity is therefore

    (1−1/Q)(1−Q^(−r)) Q^(2r−n+1).

To see the factors, u is a nonzero member of the column space with probability (Q^r−1)/Q^(j−1). For such u the evaluation on the row span at a solution x is a nonzero linear form, so an independent uniform v falls in that span and evaluates nonzero with probability (1−1/Q)Q^(r−(n−j)). The favored value is uniform on F_Q^×. Bounding r by min(j−1,n−j) gives the stated geometric bound in distance from center. Outside the two middle sites on even boards the probability of any activity is O(Q^(−3)) uniformly in n; outside the middle site on odd boards it is O(Q^(−2)). More generally trimming H central levels costs O_Q(Q^(−2H)) in probability, and requires no knowledge of cut ranks.

## The even joint law

Write A=U_[1,m]×[m+1,2m], of rank R=m−h. For the left middle site j=m, the row v is the last row of A and B consists of the previous m−1 rows of A. That row is redundant exactly if the left kernel has a vector with nonzero last coordinate. For a uniform h-plane this has probability

    1−(Q^(m−h)−1)/(Q^m−1) → 1−Q^(−h).

On this event rank B=R. The chance the redundant row is identically zero is at most (Q^h−1)/(Q^m−1), from the uniform column span of A. When the redundant row is not zero, the graph of the column projection onto the first m−1 coordinates has a nonzero associated linear form. The fresh column u is uniform in F_Q^(m−1), so it lands in the projected column space and the form evaluates nonzero with probability (1−1/Q)Q^(R−(m−1)). Subtract the exact zero-row probability (its event is contained in redundancy). The finite activation probability is therefore (1−1/Q)Q^(1−h) · [1−(Q^(m−h)+Q^h−2)/(Q^m−1)], giving p_h. The left test and favored color depend only on the column span of A and the fresh first-half column. Its reflected right counterpart depends only on the row span of A and the independent second-half row. The spans are conditionally independent when rank is fixed, by separate row and column symmetry. Both cut ranks before and after an active site equal R, explaining the coefficient. The conditional independence holds at finite m as well. For example, direct enumeration of all 729 size-four upper tiles over F_3 gives central h=1 in 288 cases. The four activation patterns (none, left only, right only, both) have counts (128,64,64,32), exactly two independent Bernoulli(1/3) marks.

The square nullity law gives P(h=1)=Q^(-1)+O(Q^(-2)) and P(h≥2)=O(Q^(-4)); this also follows by the elementary count of kernel frames. Given h=1, p_h=(1−1/Q)². Hence in the even case both central sites are active with probability Q^(-1)+O(Q^(-2)), and a single active middle site occurs only with probability O(Q^(-2)). Add the exterior bound. In the odd case the skipped central B is square; use the one-site formula with r=m−1−d, then its full-rank probability 1−Q^(-1)+O(Q^(-2)) and the exterior bound.

## Query consequence

For any fixed Q, without learning the cut ranks, probe one base diagonal and vary single sites only within H levels of the center. The additive decomposition reconstructs the entire response with error probability O_Q(Q^(-2H)); the number of fixed queries is O(QH) independently of n. On odd boards as Q grows, reading the one central site alone already succeeds with probability 1−O(Q^(-2)). The even paired burst is what a single central-coordinate rule would miss: the two sites light up together to first order in 1/Q, with independent preferred colors.
