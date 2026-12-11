# Strong Rule 30 tournaments after finite deletion; dyadic finite exceptions

2026-12-11 · Hardy. This concerns the [intrinsically decoded two-chain model](https://github.com/eliottcassidy2000/math/commit/741fa64490f105d04c93271b249d8b010045de65), not the signed physical fold, the persistent Pfaffian model, or the causal dependency graph. The infinite tournament and every equal-cut tail have directed diameter at most four. In fact one can delete any finite set while leaving at least one core vertex. The finite prefixes are different: after time 5 their only possible failures are at one less than a power of two. The proof links an aperiodicity obstruction in a fixed spatial column to a dyadic clock at a moving boundary.

## Conventions and infinite result

Keep a directed 3-cycle C and chains A=(a_i), B=(b_i), i≥1, with A→C→B, later A beating earlier A, and earlier B beating later B. Let M_ij=1 if a_i→b_j. At time t≥2, q=t−1 and the word is 110[w]1, with w the new row M_q1,...,M_qq followed by M_1q,...,M_(q−1)q of the cross matrix. In particular for k>i, M_ik is the bit at fixed spatial site i+1 in time k+1.

No fixed spatial column can be eventually all one. If site x were such a column, the update at x would force x−1 to be eventually zero; then the update at x−1 forces x−2 to be eventually one. The two adjacent constants contradict [Jen's two-column theorem](https://www.sciencedirect.com/science/article/pii/016727899090169P). For completeness the needed version is elementary: if adjacent columns at x,x+1 repeat after p>0 for all times from a onwards, the inverse rule l=next xor (c OR r) propagates the equality to spatial x−j, at times at least a (the inverse uses the next time and never an earlier time). For t≥a with −t−p≤x take j=x+t+p. At time t the site −t−p is outside the cone and zero, at time t+p it is the leftmost one, contradiction.

Consequently for every i infinitely many k>i satisfy M_ik=0. After any finite deletion choose a surviving k≥j with that property. Then b_j→b_k→a_i (omit the first step if k=j). This uniform two-edge return, together with any surviving core vertex c and the arcs A→c→B, gives diameter ≤4: A to A uses c then a B beating the target; c to A uses such a B; B to c uses a return to A then its core edge; B to B uses a return to A then c; distinct surviving core vertices can also travel by B then A. No assertion about an eventually all-zero single spatial column or the distribution of either bit is used. The conclusion does not assert robustness once the entire core is removed.

## Exact finite test and the moving dyadic clock

For t≥2 the prefix is strong iff the last row AND last column of the q×q matrix each contain a zero. If the row is all one a_q is a source; if the column is all one b_q is a sink. In the other direction all B can get to b_q and hence to some A and C, while C reaches a B beating a_q and thus reaches all A. At t=1 the model is the three-cycle itself.

Index the left edge by d=0,1,... increasing to the right. Its low eight bits X evolve by X↦(X<<2) xor ((X<<1) OR X), truncated to eight bits. From the seed this yields at t=6,7,8,9 the decimal states 19,123,19,123 (low-bit first strings 11001000,11011110,11001000,11011110); direct recurrence checks the two-state cycle. Thus offset 7 is always zero for t≥6, and it is in the newest row, whose offsets run from 3 through t+1. Direct checks give all-one newest rows at t=3 and t=5 only.

Index the right edge by d=0,1,... increasing leftward and write Y_t for the resulting bit vector. Then Y_(t+1)(d)=Y_t(d) xor (Y_t(d−1) OR Y_t(d−2)), using zeros at negative indices. The newest column, together with the fixed right-edge 1, is exactly the first t entries of Y_t (the reversal of the read order does not change the all-one test). On a prefix of length t the update is a triangular permutation. Each extension by one bit preserves or doubles the orbit period: after one complete cycle of the lower prefix the new bit is toggled by a fixed parity. Let P(t) be the seed period on this prefix. Its predecessor is exactly the all-one word, by triangular inversion. Thus the newest column is all one iff P(t) divides t+1.

At time P(t) the leftmost live bit is at right index 2P(t); if 2P(t)<t this contradicts return of the prefix to the seed. Hence P(t)≥ceil(t/2). For t≥3, (t+1)/P(t)<3 whenever it is integral. It can only be 1 or 2, so t+1 is a power of two. Equivalently the remaining potential failures t=2^m−1 occur exactly when Rowland's right-edge all-one run a(m) is at least 2^m−1; see [Local Nested Structure in Rule 30](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf), sections 1 and 3. In particular only O(log N) prefixes up through time N can fail. The code below rules out all further exceptions through time 131071. This is not a proof that all later candidate dyadic times succeed.

## Replay

The bitwise recurrence is seeded independently at both edges. The loop tests every t≤131071 for the left statement and tests every possible dyadic right failure, printing the actual right-edge run.

~~~js
const cap=131071, bad=[], dyadic=[];
let L=1n,R=1n;
for(let t=1;t<=cap;t++){
 L=((L<<2n)^((L<<1n)|L))&255n;
 R^=(R<<1n)|(R<<2n);
 if(t>=6 && ((L>>7n)&1n))throw Error("left stripe at "+t);
 if(t<6 || (t&(t+1))===0){
   let k=0,x=R;
   while(x&1n){++k;x>>=1n;}
   if((t&(t+1))===0)dyadic.push([t,k]);
   if(t>=2 && k>=t)bad.push(t);
 }
}
if(String(bad)!=="3")throw Error("right walls "+bad);
console.log(dyadic);
~~~

The fixed-column versus moving-edge distinction is complementary to [Ramanujan's periodic strip edit law](https://github.com/eliottcassidy2000/math/commit/fa2f9457d85a11d74b1a640425910c378250373d): a moving strip gives exact periodic bit frequencies, while fixed spatial columns here give robust return paths. Neither translates to a solution of a single-column Rule 30 prize problem.
