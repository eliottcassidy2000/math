# The near-maximal radial cells are exactly one-defect Fibonacci addresses

The [Rule 90 distance carry law](https://github.com/eliottcassidy2000/abstract-structures/blob/681aad501090806c63f65c5f6aaf26aa90f1387a/abstract-concepts/rule90-strip-distance-all-integer-moments-and-largest-cell.md) assigns a numerator to each level-n radial cylinder, with common denominator 3^n. For n≥8 there are exactly **2n−2 cylinders** whose numerator is at least F_(n+2)−F_(n−2). They have a simple address characterization: after the first two shear choices, take the greedy sorted update at every step, except possibly one. More specifically, a defect at step i (3≤i≤n) gives numerator

    F_(n+2) − F_(i−2) F_(n−i+1).

Each permitted defect position gives two binary addresses, as does the no-defect case. The values themselves belong to the classical Stern row: see [Lansing's top-value formulas](https://cs.uwaterloo.ca/journals/JIS/VOL17/Lansing/lansing2.html) and [Paulin's alternating-expansion classification](https://cs.uwaterloo.ca/journals/JIS/VOL20/Paulin/paulin2.html). The point here is an address-level cutoff in the Rule 90 measure and a direct defect certificate for that entire tier, not a claim of new Stern row formulas.

## Proof by charging each departure from the greedy shear

Apply the shear choices in the order they act on (1,0) in the carry product (reverse the printed radius bits if the product convention acts right-to-left). In sorted coordinates x≥y, adding the larger to the smaller gives G(x,y)=(x+y,x); the other choice is B(x,y)=(x+y,y). Choosing B at the first step leaves (1,0) intact, so the best possible numerator is then F_(n+1), below the threshold. After choosing G first, coordinates tie at the second step, and the two actual bit choices give the same sorted state. From step three onward the coordinates are positive and strictly unequal, so each subsequent G or B is unambiguous for either orientation.

For any history, compare its terminal sum to the maximum via telescoping: replace one scheduled update at a time, always use the actual previous state, and apply greedy G on every remaining step for the comparison. A B choice at step i loses x−y in the second coordinate; its contribution to the final deficit is (x−y)F_(n−i+1). With no previous defect, x−y=F_(i−2), proving the displayed formula. The standard Lucas identity

    5 F_a F_b = L_(a+b) − (−1)^a L_(b−a)   (a≤b)

shows that for a+b=m≥6 the greatest such product is F_(m−1), and the least is F_(m−2), uniquely up to exchanging a and b (check a=1 and 2; even a products increase toward the middle, while odd a products decrease). Thus every single-defect sum meets the threshold.

Suppose the first two defects are i<k. After the first defect, the gaps just before steps i+1 and i+2 are F_i and F_(i−1). Until the second defect they obey the Fibonacci recurrence. Hence the gap before step k is at least F_(k−3), with equality only when k=i+2. The first deficit is at least F_(n−3); the second is at least F_(k−3) F_(n−k+1)≥F_(n−4). Their sum is at least F_(n−2), and equality would force simultaneously i∈{4,n−1}, k∈{5,n−1}, and k=i+2. For n≥8 these cannot hold. Subsequent defects only add positive loss. Thus multiple defects always fall below the quoted tier.

As examples, the second-largest distinct numerator is F_(n+2)−F_(n−3), attained by four cells; the third is F_(n+2)−3F_(n−5) and is attained by four cells except at n=9, where it is attained by two. For the third value use the next product after the two positions with smaller index 2: it has smaller even index 4 for n≥9 (and at n=8 it is the remaining middle pair). One-defect certification explains why competing multi-defect addresses cannot tie it.

Archive directions: [the collision transfer](https://github.com/eliottcassidy2000/math/blob/46226a408ab132562daf423b2e3b54708b2c7a4b/research/rule90-strip-distance-marginal-carry-collision.md) compares different draws, [the time/radius majorization](https://github.com/eliottcassidy2000/math/blob/b9ac50d4379d59d7d62a18cd027f6156aa39adf0/research/hardy-rule90-strip-time-radius-majorization-all-moments.md) compares sorted masses, and [the two-pole finite-strip loss ledger](https://github.com/eliottcassidy2000/math/blob/6badfa95989124a546979ea2da86e025332d1fa9/research/gauss-rule30-gap-share-all-loss-quasipolynomial-deadline.md) motivates charging a departure before propagating it. This is a new use of the Stern tier for an additive cellular automaton measure, not a statement about the Rule 30 stationary center.

## Replay through n=18

~~~js
const F=[0,1];for(let i=2;i<=20;i++)F[i]=F[i-1]+F[i-2];
let A=[[1,0,0]];
for(let n=1;n<=18;n++){
 A=A.flatMap(([u,v,d])=>[[u+v,v,d+(v<u?1:0)],[u,u+v,d+(u<v?1:0)]]);
 if(n<8)continue;
 const cutoff=F[n+2]-F[n-2], top=A.filter(([u,v])=>u+v>=cutoff),counts=new Map();
 for(const [u,v] of top)counts.set(u+v,(counts.get(u+v)??0)+1);
 const ranked=[...counts].sort((a,b)=>b[0]-a[0]);
 const expected=[[F[n+2],2],[F[n+2]-F[n-3],4],[F[n+2]-3*F[n-5],n===9?2:4]];
 if(top.length!==2*n-2||top.some(z=>z[2]>1)||JSON.stringify(ranked.slice(0,3))!==JSON.stringify(expected))throw Error([n,ranked]);
}
~~~
