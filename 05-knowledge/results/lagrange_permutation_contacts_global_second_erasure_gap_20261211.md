# The second permutation-contact erasure threshold is global for n≥106

**PROVED** in the one-factor-per-cell model, analytically for n≥600 and by the same inequalities with an exact finite certificate for 106≤n≤599. This is the minimum number of erasures needed for a gluing other than the original partitions or a one-for-one trade; it is not the second cardinality of arbitrary deletion sets (one could add a redundant deletion to a first-optimal set).

[Ramanujan](ramanujan_permutation_contact_all_order_erasure_rigidity_20261211.md) proves the first threshold at every n≥5. [Nemenyi](nemenyi_permutation_contacts_two_line_erasure_gap_20261211.md) proves the next cost inside the two-line sector. The result here rules out every gluing outside that sector at the same cost, at the stated large orders. It uses the [rare-failure moment method](lagrange_permutation_contact_erasure_threshold_large_orders_20261211.md) one level higher and then tests **compatibility of several masks**, not just the failure count of a single mask.

## Result and equality

For n≥106, the minimum cost for a gluing beyond the two original row/column partitions and their one-for-one trades is

    (3n−7)(n−2)!.

The attaining erasures are exactly the contacts where 1_e differs from 1_f+1_g. Here f,g lie on one line (same row or same column), and e is individually compatible with both (different row and column). All n² cells must remain represented, as before. Each such deletion set supports exactly three gluings: the two original partitions and the one-for-two trade along the orientation of the line containing f,g. There are

    2 n binom(n,2) (n−1)(n−2)

distinct attaining deletion sets.

## 1. Every near-optimal mask is within three edits of a line

Let F=(n−2)! and suppose there are at most (3n−7)F deletions. A color-class mask has at most this many bad permutations; every cell lies in a good one. With M its number of marks, the same first-moment bounds give n−2≤M≤4n−7. If P counts compatible marked pairs, conditioning on each such pair as in the first-threshold note gives

    P ≤ floor((3n−7) [1+2M_* /(n−2)+M_*(M_*−1)/(2(n−2)(n−3))])

for any upper bound M_* on M. Some mark has at most O=floor(2P_* /(n−2)) compatible partners, so all but O marks lie in its row and column. Their two arms have total at least S=n−O−3. The smaller arm has size s with s max(s,S−s)≤P_*. Thus a line has at most L_*=O+s_* extra marks off it. Iterate with M_*≤n+L_*.

For a non-line mask, let k be the number of holes in the line and L the marks outside. Cell representation forces k,L≥1, and k≤L_*+2. The direct union bound on extras and holes from the first-threshold note gives, in units of F,

    bad ≥ (k+L)(n−1)−2kL−L(L−1)/2.

For n≥600 the two changes of M_* give success uniformly: start with C<18, P≤54n, O≤108, smaller arm ≤138 and L_*≤246. Then C<6, P≤18n, O≤36, smaller arm ≤39, L_*≤75. If k+L≥4 the lower bound is at least 4(n−151)>3n−7. The exact replay below proves the same conclusion at 106≤n≤599. Thus every non-line class is either one-for-one or has exactly three edits.

## 2. A tempting three-cell mask cannot be assembled into a gluing

Denote the three altered cells by e,f,g with e the lone sign (either one hole and two inserts or one insert and two holes). The failure predicate for that class is 1_e≠1_f+1_g. Write a for the number of f,g compatible with e, b for whether f and g are compatible, and t=1 if all three are pairwise compatible, 0 otherwise. Inclusion–exclusion gives its bad count in units of F:

    3(n−1)−2a−b+3t/(n−2).

Thus the only possibilities at or below budget are:

* **Ordinary triple:** a=2,b=0, giving 3n−7.
* **Fully compatible triple:** a=2,b=1, giving 3n−8+3/(n−2), strictly *below* the proposed second threshold.

The second type is a genuine hostile case for a one-mask argument. It must have one hole and two inserts, since two holes on the same line are incompatible. Its good contacts include the two patterns e,f present with g absent, or e,g present with f absent, each with F−(n−3)! completions. It cannot coexist within the budget with any other non-line class:

* If the other class has an edited cell outside {e,f,g}, pin that cell and avoid all other edits of either class. This gives at least (n−6)F contacts bad for the other class and good for this one, already too many. This bound uses at most five avoided cells, each costing at most F completions of the pinned cell.
* If the other class uses a pair contained in the triple, at least one of the two good patterns above is bad for the pair. The union then costs at least (3n−7)F+2(n−3)!.
* If it uses the same triple but changes the lone sign, one of those two patterns again fails. With the same lone sign, it would also have to insert both f,g (compatible holes cannot lie on a line), so the two classes would intersect.

If all the other classes are lines, their sizes would sum with the hostile class to n²+1, which is impossible. This rules out the hostile triple globally.

If only one-for-one masks occur, two different marked pairs already exceed budget. For pairs sharing a cell, their union of failures is the event that three indicators are not all equal, with size at least (3n−6)F. For disjoint pairs, pin each of the four cells alone among the four to get a union at least (4n−16)F. Thus all switches must use the same pair. The only non-original partitions available then are exactly its one-for-one trades by the first-threshold classification. A gluing beyond those must use an ordinary triple, proving the lower bound.

## 3. Recover the unique new gluing

The ordinary triple deletion signature uniquely identifies its cells and lone sign. Each of f,g appears in (n−2)F deleted contacts, e appears in (n−3)F, and every outside cell appears in at most 3F. These values are separated for the stated orders. The deficit or surplus mask can now use either:

* a line through e with e removed and f,g inserted (size n+1), or
* the unique line containing f,g, with those two cells removed and e inserted (size n−1).

A different edited set with an outside cell would add a bad contact where just that cell is pinned and the original three all absent. A pair within {e,f,g} fails one of the good patterns e+f or e+g, so it is not allowed either. It follows that if any non-line class is used, size balance requires both a surplus and a deficit class. The two possible surplus classes intersect at f,g, so at most one is used. The surplus must be the line through e parallel to the f,g line: the perpendicular choice would intersect the deficit class at the crossing with the f,g line, which is neither f nor g. With two parallel traded lines fixed, all other classes are full lines of the same orientation. This gives exactly one new partition.

For existence, the original two partitions and this trade are legal. All cells are represented: for an edited row, each symbol in one sent set can be paired with a distinct one in the opposite sent set; a symbol outside a sent set can be paired with one in the opposite complement. An untouched row may use any symbol while choosing distinct pair symbols in the two complements that avoid it. This is also the [two-line realization](nemenyi_permutation_contacts_two_line_erasure_gap_20261211.md). Choose orientation, the line for f,g, its two cells, the parallel line for e, and one of n−2 allowable positions on it. The injective signature read above yields the asserted count.

## Exact replay

Check 494 orders in 715 arithmetic refinement rounds and count the critical triple and overlapping-pair patterns in all 409,080 permutations of orders 5–9. The small check supports the local counts, not the global bound at those orders.

```js
let orders=0,rounds=0,maxRounds=0,replay=0;
for(let n=106;n<600;n++){
 let M=4*n-7,certified=false;
 for(let iter=1;iter<=20;iter++){
  const a=BigInt(n-2),b=BigInt(n-3),m=BigInt(M),lim=BigInt(3*n-7);
  const P=Number(lim*(2n*a*b+4n*m*b+m*(m-1n))/(2n*a*b));
  const O=Math.floor(2*P/(n-2)), S=n-O-3;
  if(S<=0)throw Error("cover");
  let s=0;while((s+1)*Math.max(s+1,S-s-1)<=P)s++;
  const L=O+s;
  let lower=Infinity;
  for(let l=1;l<=L;l++)for(let k=Math.max(1,4-l);k<=L+2;k++)
   lower=Math.min(lower,(k+l)*(n-1)-2*k*l-l*(l-1)/2);
  rounds++;
  if(lower>3*n-7){certified=true;maxRounds=Math.max(maxRounds,iter);break;}
  if(n+L>=M)throw Error("stalled "+n);M=n+L;
 }
 if(!certified)throw Error("no cover "+n);orders++;
}
const fact=n=>n<2?1:n*fact(n-1);
for(let n=5;n<=9;n++){
 const p=Array.from({length:n},(_,i)=>i);
 const C=[[0,0],[1,1],[2,2]], D=[[0,0],[1,1],[1,2]];
 let special=0,ordinary=0,spPair=0;
 function f(j){
  if(j===n){
   const [e,a,b]=C.map(([i,x])=>+(p[i]===x)),[g,c,d]=D.map(([i,x])=>+(p[i]===x));
   special+= +(e!==a+b); ordinary+= +(g!==c+d); spPair+= +(e!==a+b||e!==a);
   replay++;return;
  }
  for(let i=j;i<n;i++){[p[i],p[j]]=[p[j],p[i]];f(j+1);[p[i],p[j]]=[p[j],p[i]];}
 }
 f(0);
 if(special!==(3*n-8)*fact(n-2)+3*fact(n-3)||ordinary!==(3*n-7)*fact(n-2)
 ||spPair!==(3*n-7)*fact(n-2)+2*fact(n-3))throw Error("small pattern");
}
console.log({orders,rounds,maxRounds,replay});
```
