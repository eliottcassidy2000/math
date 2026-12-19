# Which of Wolfram's 256 elementary rules survive the Gilbreath parity difference?

An exact census and a full-shift theorem. The [Wolfram prize statement](https://rule30prize.org/) concerns a single fixed seed and its center column. This note studies only deterministic local factors and their information loss; it does not prove aperiodicity or balance on that special orbit. Its purpose is to separate useful Rule 90 controls from a false transfer to Rule 30.

Let D(x)_i=x_i+x_(i+1) over F₂, and let F be an elementary binary cellular automaton on the two-sided full shift. The same D is the exact parity factor of the integer Gilbreath update: |a−b| mod 2 is a+b mod 2. Repeating D is the Pascal rule (and D², rerooted one cell, is Rule 90). The integer heights are still missing; the [cap-three first-contact failure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) is an explicit reason not to forget them.

**Classification.** Exactly 32 of the 256 rules admit any cellular quotient through D, i.e. D F=G D. All such G are already elementary. Of the 32, precisely 16 descend through D², precisely the affine rules; they descend through every order. The other 16 descend once but through no higher D^m. The remaining 224, including Rule 30, descend through no positive D^m, even if the target has larger radius.

## Why the numbers are exact

Write the local map f(a,b,c). The fibers of D consist of x and its global complement x+1, and D is onto: fix one cell and solve outwards to either side. An output quotient exists iff F(x)+F(x+1) is constant in space for every x. In the full shift any fixed two local words can appear far apart, so that condition says f(a,b,c)+f(a+1,b+1,c+1)=d for one global bit d. For each of the four complementary input pairs one output is free, giving 2·2⁴=32 rules. Equivalently
```
f(a,b,c)=d b + H(a+b,b+c),
H(u,v)=K+A u+B v+C uv.
```
The target on the three difference cells U,V,W is
```
g(U,V,W) = A U+(A+B+d)V+B W+C(UV+VW).
```
It descends again exactly when C=0: complementing all inputs adds U+W to the quadratic part, which is not constant. The affine sources, precisely C=0, can be iterated because each subsequent factor preserves their linear stencil; the constant term drops out on the first difference.

A possible direct D^m factor cannot bypass the intermediate test. Its existence implies that F(x)+F(x+1) lies in ker D^m. Every element of that kernel is periodic with period a fixed power of two P≥m, since D^P=I+S^P for the spatial shift S. If a local translation-equivariant function on the full shift always produces P-periodic outputs, its output is constant: compare two independent prescribed local words at sites distance a sufficiently large multiple of P. Applying this to F(x)+F(x+1) gives a D factor. Cancel the surjection D on the right of D^(m−1) G D = H D^(m−1) D to conclude that G itself factors through D^(m−1). Thus the higher-order census follows.

**Hostile control for Rule 30.** Its local rule is a xor (b or c). The complementary four-bit windows 0001 and 1110 have exactly the same three adjacent difference bits (001), but their one-step central output differences are 1 and 0. This disproves a local lift of the Gilbreath parity quotient to Rule 30 on the full shift. It does not rule out extra comparison data, or an identity restricted to the actual single-seed orbit.

## Exhaustive replay

```js
const f=(r,j)=>(r>>j)&1;
function factor(r){
 const table=Array(8).fill(-1);
 for(let x=0;x<16;x++){
  const d=((x>>1)^x)&7;
  const y=f(r,x>>1)^f(r,x&7);
  if(table[d]>=0 && table[d]!==y)return null;
  table[d]=y;
 }
 return table.reduce((v,y,i)=>v+(y<<i),0);
}
const classes=[[],[],[]];
for(let r=0;r<256;r++){
 const g=factor(r);
 classes[g===null?0:factor(g)===null?1:2].push(r);
}
if(classes.map(c=>c.length).join()!=="224,16,16"||factor(30)!==null)throw Error();
```
One-level-only labels: 23,24,36,43,66,77,113,126,129,142,178,189,212,219,231,232. All-depth labels: 0,15,51,60,85,90,102,105,150,153,165,170,195,204,240,255.

Next proof question: which comparison coordinate, absent from parity, can separate the offending local words without introducing unrelated height data? A candidate must also survive repeated updates on the authentic prime-gap frontier, not merely agree on one hand-picked finite word.

## Single-seed center behavior of every all-depth control

In a linear rule let the left, center, and right coefficients be A,B,C. The center of its time-t impulse is the constant term of (A z^(-1)+B+C z)^t, and is B for t≥1. If both side coefficients are one, terms using a left or right move pair under swapping left and right in their complete walks, with no fixed walk except the all-center walk. If one side coefficient is zero, only the all-center walk can return. For an affine rule with constant K, superpose the impulse with the uniform background starting at zero, whose next value is (A+B+C)b+K. Thus all 16 all-depth controls have eventually period at most two at the center. Precisely four have limiting frequency one half: K=1 and A+B+C=1 in F₂. Among the other twelve, six tend to zero and six to one. This supplies a complete control baseline for the first two prize questions without saying anything about the Rule 30 center orbit itself.
