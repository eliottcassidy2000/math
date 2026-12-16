# A 306-wrap literal Petersen bank on both rails

The [private-factor bank](https://github.com/eliottcassidy2000/math/blob/e99c8c0dac1999de330e54d0f0578df6b53874be/research/heraclitus_collatz_petersen_explicit_bounded_wrap_product_banks_20261216.md) used 18,432 wraps. The [shifted-coefficient bank](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) reduced this to 311 and 312. Taking **least common multiples** and using **one shared column** gets **306 on both rails**, including for the two-cell version that removes the hidden baseline. This is an upper bound, not the minimum.

Use the Petersen labeling with root 0 and neighbors 1,2,3; the child hexagon 4,5,6,7,8,9 has parents 1,2,3,1,2,3. Assign the ten coefficients in the replay. For edge ij put B=lcm(a_i,a_j). No third coefficient c divides B: even the full product reduces modulo c to (a_i−c)(a_j−c), a nonzero integer of magnitude at most 100<c. It also follows that all 15 least common multiples are distinct. Their maximum is D=91203.

Let V=1536T+1, U=D·1536T+307200+u and M=UV. Use u=1 and δ_i=a_i−297 for the first rail; use u=1535 and δ_i=309−a_i for the second. In both cases 1≤δ_i≤11, and m_i=a_i M−δ_i and m_i+12 are the [actual signed merger orders](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). The cell (U,BV) has product BM. At each endpoint the two quotient floors are q=B/a_i and q−1; elsewhere both floors agree for large T because B/a_i is not an integer. The exact flip support is the edge. This does not claim a common raw baseline.

For a second cell use (U−D,B(V+1)). Its product exceeds BM by B(U−DV−D)=B(124794+u), independent of T. At selected scales this passes the upper-order boundary: the displacement exceeds (12−δ_i)B/a_i. At lower orders it leaves the quotient unchanged, and at all unselected scales it stays a bounded distance from BM and crosses no boundary for large T. XOR the two residue parities after XORing each with the known product parity. The derived edge report is zero on every smaller order, and gives endpoint incidence on the larger orders. All 30 addresses have distinct products for large T, so one wrong physical report can affect at most one derived edge report. It takes two physical reads per queried edge.

The same square of radius R=max(U,D(V+1)) holds both banks. Its squared radius divided by the smallest table order tends to D/298=306+15/298<307. In particular every address lies below the 307th wrap for large T. The result does not solve the square-root product problem at the three-wrap order-identification threshold of the different 30-wrap template.

```js
const a=[298,301,302,305,303,306,300,308,304,299].map(BigInt);
const E=[[0,1],[0,2],[0,3],[1,4],[2,5],[3,6],[1,7],[2,8],[3,9],[4,5],[5,6],[6,7],[7,8],[8,9],[9,4]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const B=E.map(([i,j])=>a[i]*a[j]/gcd(a[i],a[j])),D=91203n;
if(B.some(x=>x>D)||!B.includes(D)||new Set(B).size!==15)throw Error("coefficients");
for(const rail of [0,1])for(const T of [1n,2n,10n,100n]){
 const V=1536n*T+1n,U=D*1536n*T+307200n+(rail?1535n:1n),M=U*V;
 const m=a.map(x=>x*M-(rail?309n-x:x-297n)),m0=m[0];
 const R=U>D*(V+1n)?U:D*(V+1n);
 if(R>=m0||R*R>=307n*m0||m.some(x=>x<m0||x%1536n!==(rail?1227n:297n)))throw Error("aperture");
 const seen=new Set();
 for(let e=0;e<15;e++){
   const P=B[e]*M,Q=B[e]*(U-D)*(V+1n);
   if(P===Q||seen.has(P)||seen.has(Q))throw Error("alias");
   seen.add(P);seen.add(Q);
   for(let i=0;i<10;i++){
     const s=BigInt(E[e].includes(i)),lo=m[i],hi=lo+12n;
     if(((P/lo)^(P/hi))%2n!==s||((P/lo)^(Q/lo))%2n!==0n||((P/hi)^(Q/hi))%2n!==s)throw Error([e,i]);
   }
 }
}
```

## The single-slice obstruction

For one interval per vertex, make an edge exactly when some point is covered by just those two intervals. The possible exact-pair graphs are precisely **caterpillar forests**: every tree becomes a path after deleting its leaves.

Choose one witness for each edge and order the witnesses. Each vertex's incident edges occupy a consecutive block. A cycle would give a contradiction at its second witness: both endpoints of the first cycle edge need another cycle incidence, so both must be present at the second witness, repeating that edge. Furthermore, an edge in the interior of a vertex's block goes to a leaf: the other endpoint is absent at both adjacent witnesses, so its interval cannot reach any other witness. Consequently the forest has at most two non-leaf neighbors at each vertex. For the converse, order a caterpillar along its spine and insert the edges to a vertex's leaves between its incoming and outgoing spine edges. Use the resulting blocks as intervals, and give isolated vertices unused points.

One wrap slope gives one interval per scale, so cannot produce even a single cyclic exact-pair graph by itself. On one spatial slice the same applies to unpruned Gilbreath cone footprints; it does not apply to punctured Pascal supports or establish an actual prime-gap bound. In the distinct Mordell norm calculation it is likewise the *global* denominator lcm over shifts, not the separate existence of a good read at each branch value, that has to be certified. The two mechanisms use different objects.

## A limitation of the centered quadratic lift at three wraps

For the *different* first rooted low-wrap layout, the root M and one neighbor (21M+102)/11 (or its reflected offset) already block the most direct common centered-quadratic construction. Suppose M(T)=A T²+C, where both affine orders are integer polynomials, and require each prospective product family to be the product of two rational affine linear factors in T. If the product stays in a fixed 12-wide first-wrap strip for arbitrarily large T, its difference from the smaller order is an integer constant k in [0,11]. Consequently it factors as a polynomial L T²+c+k, with L>0 and c,k integral. Its discriminant shows that −(c+k) must be zero or the squarefree part sf(L) times an integer square. In particular two distinct product offsets imply sf(L)≤11, and three imply sf(L)≤2.

For the two orders, their leading terms are A and 21A/11. Their squarefree parts, multiplied, have squarefree part 231. They cannot both be at most 11, since their product would be at most 121. Thus not even two distinct first-strip affine-factor families at *both* scales can come from this centered template. This does not exclude a noncentered quadratic, unequal wrap numbers, sporadic square crops, or a different decoder. It pinpoints why simply replacing the CRT factor choices by a shared square parameter cannot establish the proposed square-root lift on the given layout.
