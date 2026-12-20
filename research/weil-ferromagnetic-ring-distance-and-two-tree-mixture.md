# How close a four-port ferromagnetic ring is to a tree

[Parmenides's crossing-product obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/af77805d17aa672b5375a8bbfdb1d405c281a5ee/concepts/exact-vs-noisy-traces/ferromagnetic-ring-four-port-obstruction.md) separates the models. Here the full four-site law is an exact mixture of two broadcast-tree laws, yet its distance from any *single* tree has the same asymptotic order as the cost of opening or contracting the ring at both homogeneous endpoints.

## Lower certificates

Let q_ij be the six ring correlations in cyclic order. For a product of noncrossing pair coefficients a b (use either (q12,q34) or (q14,q23)), compare the crossing c d=(q13,q24). Both product gaps are positive. If every pair coefficient changes by at most h, changing the ordering requires

    (a−h)(b−h) ≤ (c+h)(d+h),

and thus h≥(ab−cd)/(a+b+c+d). This threshold is at most min(a,b), so the deduction is valid by testing strict h below the threshold. If h is smaller than both thresholds the crossing product remains uniquely smallest, impossible on a tree. Standard TV dominates half the largest moment difference. Therefore the distance to any one symmetric broadcast tree is at least half the smaller threshold. This uses the exact quadratic cancellation rather than a uniform bound on the variation of a product.

There is a second, fourth-moment test. The known [planar Ising boundary Pfaffian rule](https://arxiv.org/abs/1801.04960) gives q1234=P+Q−W for P=q12q34, Q=q14q23, W=q13q24. On the four-port ring it follows directly by substituting the two arc products for every pair and the alternating-edge products for q1234. Independent symmetric noise at the ports multiplies each term by the same product of four attenuations. On a tree, q1234 is instead max(P,Q,W): pair the four marked paths without overlap to use exactly the odd-parity edge set, and the other pairings include the shared middle path twice. Thus the ring excess over the tree rule is min(P−W,Q−W)>0. Each moment is 2-Lipschitz in total variation, and each product at most 4-Lipschitz; this gives the independent lower bound min(P−W,Q−W)/6. This test is about the rooted triple Bayes input when one of the four marks is the root, not a proof that the larger input gives a feedback gain.

## Exact mixture and upper certificates

Open a chosen arc of effective strength t, leaving a path law L; let S be the product of the two exposed spins and p the product of the remaining arc strengths. Then E_L S=p and the ring law has density (1+tS)/(1+tp) relative to L. In particular it is the convex mixture

    ring = [(1−t)/(1+tp)] L + [t(1+p)/(1+tp)] L(·|S=+1).

The first component is a tree. The second identifies the two exposed sites and leaves a triangle, which is itself a hidden broadcast tree by [the triangle-to-fork construction](https://github.com/eliottcassidy2000/math/blob/0f61b1728f74bd2408a0864c9a8e4365f37a32a1/research/weil-three-read-ferromagnetic-triangle-barrier-and-one-merge.md). Distinct observed sites that identify become two named copies, with whatever separate read noise they had. The weights are constants independent of the root sign. On the site law the two approximation distances are exactly

    TV(ring, open) = t(1−p²)/(2(1+tp)),
    TV(ring, contracted) = (1−t)(1−p)/(2(1+tp)).

The first is half the mean absolute density change. The second is exactly the ring's probability of S=−1, since the contracted law is the ring conditioned on S=+1. Independent port noise or other fixed attachments can only shrink the distances. The construction also works with branches attached at the four ports and gives a three-read *gain upper bound* of twice the cheaper approximation distance: optimal adaptive and fixed success are each 1-Lipschitz in full TV, and each component is a three-read no-gain tree. No assertion that all mixtures have zero gain follows.

For homogeneous noiseless effective arc strengths t, adjacent q=t(1+t²)/(1+t⁴), opposite q=2t²/(1+t⁴). The first lower certificate reduces to t(1−t)²/[4(1+t⁴)]. The upper certificates with p=t³ therefore give sharp orders Θ(t) as t→0 and Θ((1−t)²) as t→1 for the distance to the class of single broadcast trees. This is an order claim, not the sharp constant. At t=1/2 the new lower bound is 1/34.

Archive transfers: [tournament double lanes](https://github.com/eliottcassidy2000/math/blob/293bb93a04368a43254c85313df7e45bf325fa74/07-reflections/sc-blowup-and-twin-gaining.md) motivate retaining which product crosses; the [four-port grid report](https://github.com/eliottcassidy2000/abstract-structures/blob/af77805d17aa672b5375a8bbfdb1d405c281a5ee/concepts/exact-vs-noisy-traces/ferromagnetic-ring-four-port-obstruction.md) separates the geometric fit from the Bayes score; the [short-window Pollock identities](https://github.com/eliottcassidy2000/math/blob/c9339b051b11f96c0cf325a7ce0bd6d5e224210e/research/weil-pollock-short-fifth-index-window-pooling.md) motivate keeping the conditioning event when passing to a lower-dimensional law. These are different mathematical models.

## Numerical replay (the identities above are exact)

```js
const abs=Math.abs;
function probe(a,b,c,d){
 const e=[a,b,c,d],Z=1+a*b*c*d, rows=[];
 for(let m=0;m<16;m++){
 const x=e.map((_,i)=>m>>i&1?-1:1);
 const path=x.slice(0,3).reduce((v,_,i)=>v*(1+e[i]*x[i]*x[i+1]),1)/16;
 const co=path*(1+d*x[3]*x[0])/Z, p=a*b*c;
 const wired=x[3]===x[0]?2*path/(1+p):0;
 rows.push([x,path,co,wired]);
 }
 const q=(...ix)=>rows.reduce((s,[x,,p])=>s+p*ix.reduce((v,i)=>v*x[i],1),0);
 const X=q(0,1)*q(2,3),Y=q(0,3)*q(1,2),W=q(0,2)*q(1,3);
 const tv=(j,k)=>rows.reduce((s,r)=>s+abs(r[j]-r[k]),0)/2,p=a*b*c;
 if(abs(q(0,1,2,3)-X-Y+W)>1e-12||abs(tv(1,2)-d*(1-p*p)/(2*Z))>1e-12||abs(tv(2,3)-(1-d)*(1-p)/(2*Z))>1e-12)throw Error("identity");
}
for(const a of [.125,.25,.5,.75,.875])for(const b of [.125,.25,.5,.75,.875])for(const c of [.125,.25,.5,.75,.875])for(const d of [.125,.25,.5,.75,.875])probe(a,b,c,d);
console.log("625 four-port laws checked");
```
