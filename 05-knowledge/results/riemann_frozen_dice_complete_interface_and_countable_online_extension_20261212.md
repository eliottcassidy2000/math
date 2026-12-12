# Frozen tournament dice: the shared edge is not the interface

2026-12-12. The [finite Jeffries construction](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/jeffries-dice-tournaments/proof.md) prescribes comparison outcomes while choosing all dice jointly. Inspired by [Nemenyi's margin receipt](https://github.com/eliottcassidy2000/math/blob/a690e363b98299d3d7ad2c010c22464f211ffa9d/05-knowledge/results/nemenyi_swarm_intake_and_jeffries_dice_margin_receipt_20261212.md) and the Darby overlap test, we ask what happens if the old dice are frozen. This note treats one roll per die, not multiple roll counts.

For frozen dice D₁,…,Dₖ (independent rolls), write F(x)=(E sign(x−Dᵢ))ᵢ. Signed margin counts a face tie as zero. The exact attainable rational margin vectors for a new die are the rational points in P=conv{F(x)}: its face frequencies are the convex weights. There are finitely many evaluation vectors, and any rational target in their hull has rational convex coefficients, by solving the linear system on a minimal affinely independent support. Integer faces are enough if P is defined using x in Z. For rational faces, we can exclude any finite set of forbidden face labels without losing a vector from the hull: away from breaks the evaluation is locally constant, and at a break it is the average of the adjacent values.

## One shared edge: the exact test

All four strict incidence patterns to two anchors A,B are possible iff f_A−f_B takes both signs, where f_D(x)=E sign(x−D). Necessity follows from the difference of the opposite-signed margins. For sufficiency take each witness x and mix it with a sufficiently low or high point to make the sum of the two margins zero. This preserves the nonzero difference because the added point has zero difference. The two agreeing patterns use constants beyond both supports. Equivalently, neither anchor first-order stochastically dominates the other when rational x is allowed. Dominance persists for sums of independent rolls by coupling, so a failed edge of that specific kind cannot be repaired at another roll count.

Same arrow, opposite answers: constant 1 beats constant 0, but no new die beats 1 and loses to 0. In contrast C=(0) beats A=(−2,−2,2), and the two third-vertex roles can both attach to the *same* frozen edge: (−1) beats A and loses to C; (−3,−3,1,1,1) loses to A and beats C. A strict arrow alone is not the gluing datum.

Three anchors show why all two-anchor tests are insufficient. Add B=(−2,−2,0,0,0,2). The anchors form the strict order C beats B beats A, and every pair admits all four assignments, witnessed by x=−1,+1. Yet f_B=(f_A+f_C)/2, so no new die can beat B and lose to both ends. This is an exact linear obstruction, not a small-margin artifact.

## Recursive repair: countably many vertices, never replacing a die

The right invariant of the frozen anchors is 0 in the full-dimensional interior of P. It is necessary and sufficient to admit all strict sign patterns: if 0 is not interior there is a nonzero supporting/separating w with w·F(x)≥0 for every x, excluding a strict orthant. Interior supplies every strict or tied ternary pattern by taking a small rational vector of exactly those signs.

The invariant can always be carried forward, starting from the empty anchor set. Choose a finite rational-law die E with the desired new pattern against the old dice. Replace half of its mass with fair tails at ±H, outside *both* old and E supports with room for four evaluations ±(H−1),±(H+1). Call the new die D. Its margins against old dice are exactly half of E's, as the two tails cancel. The new polytope projects to the old one. It also contains two vectors with old coordinates zero and new coordinates +1/4,−1/4: use the fair pairs {H+1,−H+1} and {H−1,−H−1}. On the old coordinates the extremes cancel; on D, one value beats or loses to all its faces and the other misses one tail of mass 1/4. Any supporting or separating linear functional at zero must vanish on the new axis by these opposite vectors, then vanish altogether by the old interior. This proves the invariant without changing any old die.

Consequently every countable labelled tournament can be realized *online* by independent finite dice with integer face labels and signed comparison; the new vertex reveals only its incidences to the earlier ones. Ties can be specified, too. For literal strict-majority wins, use rational labels and avoid the finitely many old face labels at each step, which costs no attainable vectors by the first observation. Each pair then has zero probability of an equal face. There is no assertion of uniformly bounded face count or support; nor is this a dice realization of arbitrary times using already frozen dice.

## Receipt and scope

Pin: one-roll exact margin geometry and countable extension, not an audit of the finite multitime theorem. Decisive lemma: adding symmetric tails supplies an opposite pair in the kernel of the projection while preserving old signs. This is the same kind of missing data as the role swap in the [actual Darby diamond](https://github.com/eliottcassidy2000/math/blob/a81e340c09edf931b08e3b8f478d4c402dbeb05e/research/lagrange_erdos592_actual_darby_role_swap_diamond_audit_20261212.md), but not a reduction: the dice test concerns deterministic comparison signs and not matching joint laws or excluding cross-cone triangles in #592. Useful next test there: freeze the full joint law on two shared edges, rather than their two probabilities. The two negative controls here are an ordered pair of constants and an affinely dependent triple with the same positive result on every two-anchor test. The replay checks all 27 ternary profiles of a concrete frozen cyclic triple, and verifies the kernel repair for each choice. Run the JavaScript below in Node; successful completion has no output.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const W=(a,b)=>a.flatMap(x=>b.map(y=>Math.sign(x-y))).reduce((p,q)=>p+q,0);
const A=[-2,-2,2], C=[0], B=[-2,-2,0,0,0,2], L=[-1], R=[-3,-3,1,1,1];
ok(W(C,A)>0&&W(C,B)>0&&W(B,A)>0,"strict orders");
ok(W(L,A)>0&&W(L,C)<0&&W(R,A)<0&&W(R,C)>0,"two wings");
for(const [a,b] of [[A,B],[A,C],[B,C]]){
 const d=Array.from({length:7},(_,j)=>j-3).map(x=>W([x],a)*b.length-W([x],b)*a.length);
 ok(Math.min(...d)<0&&Math.max(...d)>0,"pair crossing");
}
for(let x=-3;x<=3;x++)ok(W([x],B)===W([x],A)+3*W([x],C),"affine obstruction");
for(let x=-1;x<=2;x++)ok(W([x],[0])>=W([x],[1]),"frozen obstruction");
const shell=(d,h)=>[...d,...d,...Array(d.length).fill(-h),...Array(d.length).fill(h)];
const a=[A,C,R].map((d,i)=>shell(d,8*(i+1)));
for(let n=0;n<27;n++){
 const t=Array.from({length:3},(_,i)=>Math.floor(n/3**i)%3-1);
 const c=[2*(t[0]-t[1]),2*(t[1]-t[2]),2*t[2]-t[0]];
 const d=c.flatMap((u,j)=>Array(Math.abs(u)).fill(Math.sign(u)*(8*(j+1)+1)));
 const p=12-d.length;ok(p>=0,"cap");
 const e=[...d,...d,...Array(p).fill(25),...Array(p).fill(-25)], f=shell(e,32);
 for(let i=0;i<3;i++){
  ok(W(e,a[i])*12===t[i]*e.length*a[i].length,"exact margin");
  ok(W(f,a[i])===2*W(e,a[i]),"old margin only halves");
  ok(W([33,-31],a[i])===0&&W([31,-33],a[i])===0,"zero projection");
 }
 ok(2*W([33,-31],f)===f.length&&2*W([31,-33],f)===-f.length,"new opposite rays");
}
```
