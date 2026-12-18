# The first cross rung is sharp through shore size twenty

Continue the [first-rung lower bound and minimum-cross construction](https://github.com/eliottcassidy2000/math/blob/06b5c37b62c8f8ee9050f9363cbfc91324f79a31/research/weil-gilbreath-first-cross-rung-minimum-cross-and-sharp-small-shores.md). For even s≥14, cut demand 2s−1 on two labelled shores of size s needs at least

    s² − s/2 + 4

distinct pair reads. In particular the exact global optimum for s=14,16,18,20 is **193, 252, 319, 394**, respectively. The known minimum-cross construction attains these four values. The general optimum beyond twenty is not asserted.

## Setup

Write c(v) for cross degree, h(v) for omitted within-shore degree, and δ(v)=c(v)−h(v). Let X be the total number of crosses. From the mixed cuts on two vertices,

    δ(a)+δ(b) ≥ 1+2 x_ab.

If E=s²−s/2+3, the total of all δ is s+6. Summing mixed-pair cuts gives X≤3s. The previous lower bound already rules out every smaller budget for the stated sizes. We now exclude E.

### Neither shore has a cross-isolated vertex

The two shore minima sum to one: a greater sum forces total δ≥2s. Subtract the shore minima and call the resulting nonnegative labels the excesses. They sum to six; each cross requires excess sum at least two. Each shore has a zero label and therefore the opposite shore has a vertex of excess at least two. Call those vertices high. Orient the shores so the minimum m on A is at least one. The possibilities for the counts of high vertices on A and B are (1,1), (2,1), and (1,2).

* **(1,1).** Every zero in A has cross degree one (its unique possible neighbor is the opposite high vertex). So m=1 and those zeros omit no within-shore edges. At most two other A vertices have positive labels besides its high vertex. The high A vertex must meet at least s−3 B zeros, and its δ is at most 5, from m=1 plus an excess at most four. It needs at least s−8 omissions, but its only possible endpoints are at most two positive A vertices.
* **(2,1).** All three high labels are two, and there are no labels one. Again m=1 and the A zeros omit nothing. The two high A vertices each omit at most one internally, so their cross degrees are at most four. They cannot cover the s−1 B zeros.
* **(1,2).** All three high labels are two and m is either one or two, since an A zero has at most two cross neighbors. If m=2 all A zeros omit nothing, but the high A vertex has at least s−2 cross neighbors and δ=4. If m=1, let j be the number of crosses from the high A vertex to the two B highs. It has s−2+j crosses and omits s−5+j within A. Each of these omissions lands at an A zero with two crosses, because δ=1 there. Hence the two B highs together receive at least (s−1)+(s−5+j)+j crosses and omit at least 2s−10+2j edges in total as incidences. But every B zero has just one cross and omitted degree one, and the high-high edge contributes at most two further incidences. The two B highs can omit at most s incidences. Thus s≤10.

### An isolated vertex on A

Every B vertex has δ=1+w with w≥0. Write W=Σ_B w, and Z=X−s, so W=Z−2D_B, with D_B the number of within-B omissions. In particular W≤2s. The A δ sum is 6−W. If D_A counts within-A omissions, the assumed total forces

    E=s²+(Z+W)/2−D_A,   hence D_A≥s/2−3+W≥4+W.

**Some w is zero.** Then all A δ≥0. A zero-w column is covered and its neighbors have δ≥2, so W≤4. Call A rows high if δ≥2, middle if δ=1, and low if δ=0. Only high rows connect to zero-w columns; middle and low rows can connect only where respectively w≥1 and w≥2. An inactive A row omits nothing.

* W=0 leaves at most three high rows and at most three omissions. W=1 leaves at most two high rows; a middle row can have only one cross and thus no omission, giving at most one omission in total.
* W=2 spread over two columns of weight one leaves no active low rows. If there are two highs they exhaust the A budget of four. If there is one high, at most two middle rows can omit at most one incidence each. In either case D_A≤2.
* W=2 concentrated at one column: low rows can touch only that column and have omitted degree one if active; middle rows omit nothing. With just one high, each ordinary column has cross degree one, so no within-B omission is possible anywhere. The exceptional column has degree three, hence there are at most three active low rows. With two highs there are no middle rows. Let k ordinary columns have two crosses, so they supply k within-B omitted incidences altogether. If l low rows are active, the exceptional column has omitted degree at least l−3, hence l≤k+3. The two high rows have at least s−1+k crosses in total, giving at least s−5+k within-A omitted incidences there. They can receive at most l+2 incidences from the low rows and their own possible common edge. This forces s≤10.
* W=3: precisely one high and at most one middle row. If the three positive columns all have weight one, low rows are inactive and at most one omission is possible. Otherwise there is exactly one column with weight ≥2, and at most two positive columns. Ordinary columns have cross degree one and cannot omit inside B; thus within-B omissions can only join positive columns. The low rows can contribute at most four omitted incidences at the strong column, and the possible middle row at most one further incidence. Every A omission hits one of these rows, so D_A≤5.
* W=4: precisely one high and no middle row. All ordinary columns again have omitted degree zero. Let q be the number of positive columns. The high row has omitted degree at least s−q−2, and can omit only to active low rows. If there is a column with weight ≥2, q≤3. The total cross capacity on such columns is at most eight: the partition 2+2 gives two columns of capacity four each, while 4, 3+1, and 2+1+1 each give one strong column of capacity at most five. Hence there are at most eight active low rows, fewer than s−q−2. The partition 1+1+1+1 has no active lows at all.

**All w are positive.** Their minimum is one or two because W≤2s. If it is two, all w=2 and Z=W=2s; B has no omissions and every B cross degree is three. Every A row has δ≥−2, and an active row has δ≥0. The sum 6−2s leaves at most three active rows, so each must touch all B vertices. Their δ sum is zero, forcing omitted degree s, which is impossible.

Otherwise the minimum w is one. Give A the nonnegative labels λ=δ+1 and B the labels μ=w−1; their sum is six, and every cross again requires label sum at least two. Each B zero needs at least two crosses and can only meet A vertices of label at least two, so the count of such highs is two or three.

* With three highs all have label two and every other label is zero. The three high A rows supply at least 2s crosses and thus at least 2s−3 omitted incidences. Their possible support supplies at most s−3 (the low rows each omit one) plus six (the three internal high-high edges counted twice).
* With two A highs and no B high, at least s−2 B zeros need both highs. The A highs' δ sum is at most four; they omit at least 2s−8 incidences. At most two low A rows have label one, and can each omit at most two incidences (they can meet only the at most two positive B columns). The other low rows omit one. Thus low incidence is at most s, and the high-high edge adds at most two. This forces s≤10.
* With two A highs and one B high, all these labels are two and others zero. Each of the s−1 B zeros has exactly two crosses and hence no within-B omissions. The B high can omit nothing and must have cross degree four. Therefore at most four A lows are active, and low A omitted incidence is at most s+2. The A highs have at least s−1 crosses each and δ=1 each, so they omit at least 2s−4 incidences, exceeding s+4 when s≥14.

All cases contradict the proposed budget.

## Matching upper bounds at four sizes

The distributed-star construction with s crosses saves F(s)=max_r min(binom(r,2),s/2−r) reads from s². At s=14,16,18,20 the savings are 3,4,5,6 and match the unrestricted lower bound. The proof above is a statement about fixed pair observations, not about Gilbreath configurations on actual primes.
