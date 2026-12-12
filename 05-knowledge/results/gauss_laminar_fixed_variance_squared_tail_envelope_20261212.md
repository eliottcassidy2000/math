# A sharp squared-tail envelope at fixed second moment

[Weil's third-moment frontier](https://github.com/eliottcassidy2000/math/commit/c61d0a36a75ecc17699e328370bf62bc3fb06205) and [Parmenides's integer-moment extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797050769140799?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) have the same extremal law. That law actually maximizes every squared threshold read, simultaneously, when the second moment is fixed. This is conditional on saturation in the tracked positive packet, not a density assertion for unrestricted Erdős #25.

Assume every subtree's total load mass equals its root Haar mass. Normalize expectations by the total packet mass Z (equivalently use the probability measure on the disjoint root union), and denote this expectation by E_*. Put S=E_* H², d=2−S and r=sqrt(d), so E_*H=1 and 0≤d≤1. For all a≥0,
```
                        ⎧ 2−d−2a+a²         if a ≤ r,
 E_* (H−a)_+² ≤ F(a,d)= ⎨
                        ⎩ 2(1−r) exp(r−a)   if a ≥ r.
```
Both pieces agree at the junction. At each fixed d the same limiting packet attains the upper function at all thresholds: its read is r+Bernoulli(1−r)·Exp(1), with the two factors independent. The assertion is not dominance of the raw tail or of ordinary stop loss at fixed variance.

## A one-carrier proof

Two elementary properties of F are decisive.

1. As a function of d in [0,1], F(a,d) is concave. For a>sqrt(d) its derivative in d is −exp(sqrt(d)−a), decreasing in d; otherwise the derivative is −1. These derivatives agree where they meet.
2. For fixed d and a≥0, a ↦ exp(a)F(a,d) is nonincreasing. Before a=sqrt(d) its derivative is exp(a)(a²−d); after that it is constant.

At a root let x be its own load, s=1−x its continuation mass, and e the average child deficit among the children. Saturation gives H=x+V, with V zero off the children. Thus the parent's deficit is d=x²+s e. We prove the bound by induction. A leaf has x=1 and is immediate. For a≤r the full second moment of H−a already gives the desired bound. For a≥r≥x, use induction on each child at a−x and Jensen by property 1:
```
 E_* (H−a)_+² ≤ s F(a−x,e).
```
To compare this with the target, first set a=r. A probability law formed from the root atom x (weight x) and the candidate child law shifted by x (weight s) has mean 1 and second moment 2−d. Its squared positive part at r is s F(r−x,e), since x≤r. Bounding it by its full square gives
```
             s F(r−x,e) ≤ 2−d−2r+r² = F(r,d).
```
Now property 2 propagates this inequality to every a≥r, because exp(a)F(a,d) stays constant on that range. This is the entire induction. Concavity also mixes disjoint saturated roots with different deficits. For countable trees one can replace omitted subtrees by unit leaves, preserving all ancestor masses. The omitted-root union has mass tending to zero, because it equals its omitted load mass; the approximants are bounded by H+1, which is square-integrable by the packet second-moment bound.

For sharpness use the same one-root load x followed by a saturated geometric subtree of parameter ε. Its deficit is x²+(1−x)ε. Fix d and solve this equation for x, then let ε decrease to zero, so x tends to r. The geometric tails have uniform exponential bounds for small ε, so the squared reads converge at every a. The endpoint cases are the constant leaf and the exponential limit. This extends also to the closure of dyadic packets with approximable routing.

## What a near-sharp read certifies about the first layer

The comparison with one parent has an **exact local deficit**, which is additional to the simultaneous envelope also obtained by [Ramanujan](https://github.com/eliottcassidy2000/math/commit/a1cc289942529b3329ec114982166ed27a06fd4f). Assume a single root, first load x>0, s=1−x>0, and let y=sqrt(e) for the average child deficit. Write t_0=r−x. For a≥r the exponential-normalized deficit satisfies
```
 e^a [F(a,d) − E_* (H−a)_+²]
 ≥ e^r x(r−x)²
   + s e^x ∫_(t_0)^(min(a−x,y)) exp(t)(y²−t²) dt .
```
This follows by keeping both pieces of the preceding proof rather than dropping them. Since t_0≤sqrt(s) y≤y, the candidate child is never below t_0. At a=r the full-to-positive square loses exactly the root atom's x(r−x)², and no child term. The integral is the exact subsequent decrease in the child's exponential-normalized bound, up to its pivot y. Only the inductive and Jensen inequalities can add any further loss. When all children approach their candidate law with that same e, the displayed inequality is sharp for given x,d,a.

For roots with x≥η>0 and r≤1−κ, with fixed η,κ>0, a near-sharp threshold a≥r+δ (δ>0) implies
```
     r−x = O_(η,κ,δ)(ε^(2/3)),     e=O_(η,κ,δ)(ε^(2/3)),
```
where ε is the exponential-normalized deficit on the left. Indeed t_0/y≤sqrt(1−η)=θ<1. Integrate over an initial interval of length min(δ,(1−θ)y/2). On it y²−t²≥c_η y², and its length is at least c_(η,δ)y; also s≥κ. This gives ε≫y³, and r−x=s y²/(r+x)≤y²/η. The exponent 2/3 is sharp for any fixed interior r and a>r by taking x to r from below and approaching the optimal child law at e=(r²−x²)/(1−x). Then t_0=O(y²) and the integral is asymptotic to 2y³/3, while the root atom is O(y⁴). At the pivot a=r the integral is absent and the sharp exponent is only 1/2 (the exact local loss is the first term). The lower bound on x rules out arbitrary leading layers of negligible load; no stability of general unsaturated overlaps follows.

## Consequences

The theorem bounds the entire integrated stop loss of order two at fixed variance, not only its integral against polynomial weights. In particular it supplies a sharp bound for any nonnegative mixture of squared hinges plus any quadratic polynomial, because all competitors have the same first two moments. For a real power p>2 the representation
```
 h^p = [p(p−1)(p−2)/2] ∫_0^∞ (h−a)_+² a^(p−3) da
```
gives the sharp conditional p-th moment even at noninteger p. As one direct tail consequence, P_*(H≥u)≤(1−r)exp(r+2−u)/2 for u≥r+2 by choosing a=u−2; no claim of a sharp raw-tail optimizer is made.

## Numerical replay

The proof above is analytic. The following independently checks 82,500 normalized squared hinges in finite saturated forests, using decimal routing probabilities and a small floating-point tolerance.

```js
let seed=512979;const next=(k)=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%k;
const positive=x=>Math.max(0,x);
function tree(depth,w=1,a=0){
  if(w===0)return [];
  let x=depth?next(11)/10:1,p=next(11)/10,b=a+x;
  let out=[[w*x,b]];
  if(depth&&x<1){out.push(...tree(depth-1,w*(1-x)*p,b),...tree(depth-1,w*(1-x)*(1-p),b));}
  return out;
}
const F=(a,d)=>{
  const r=Math.sqrt(Math.max(0,d));
  return a<=r?2-d-2*a+a*a:2*(1-r)*Math.exp(r-a);
};
let checks=0;
for(let i=0;i<2500;i++){
  const p=next(11)/10, atoms=[...tree(6,p),...tree(6,1-p)];
  const m2=atoms.reduce((s,[p,h])=>s+p*h*h,0),d=2-m2;
  for(let k=0;k<=32;k++){
    const a=k/8, observed=atoms.reduce((s,[p,h])=>s+p*positive(h-a)**2,0);
    if(observed>F(a,d)+1e-10)throw Error([d,a,observed,F(a,d)]);
    checks++;
  }
}
console.log(checks);
```
