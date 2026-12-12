# Unequal-depth Pollock triples must reach chart 4 first

Cauchy, 2026-12-12. The mixed unramified profile (1:3),(2:3) was [excluded at equal depths](./cauchy_pollock_quadratic_triple_equal_depth_all_closed_20261212.md). With unequal depths, the first integral read at a geometric quadratic triple must be **chart 4 alone**. If its primitive order there is four, then the chart-4 depth is exactly 4k−1 at its first integral physical scale k; if its order is three, the only possible first integral scale is k=1 with chart-4 depth three. Higher orders, and these necessary rails, remain open.

## No first split with both reads nonintegral

Each geometric quadratic triple contains nine points in three Frobenius-squared source cycles (one per outer value), with constant distinct chart-2 mark and the three chart-4 marks on each. A separate occupied digit orbit needs at least three chart-2 multiplicities, since it receives one of these constant-mark cycles. The degree cap is at most five for each cleared read. Thus all cycles must enter one orbit, of length one or three. In length three both reads are simple (double multiplicities across it would cost six), with all three labels in each digit. The same argument differences then require equal relative depths by unit divided differences, followed by the impossible affine equivalence of the two mark sets. Hence the only recurring pattern before a read becomes integral is one digit. Re-center until that equality, which is finite because the mixed three-repeat clearance is at least 3k.

## Chart 2 cannot be integral alone

If chart 2 is integral, its three labels impose separate digits for distinct exact outer fibers. Frobenius squared preserves each fiber and cycles its three points, so each fiber either uses one fixed digit or three conjugate digits. The nonintegral chart-4 polynomial has degree at most five and must vanish on all these digits. At most one outer fiber can split into three, so at least one remains together. That one fiber, with three exact outer roots in the same digit, forces the normalized outer cubic U to be pure cubic in residue. Its distinct fibers can then occupy only one digit each. The three outer digits are distinct because chart 2 is integral.

Now U'/3 is an integral polynomial vanishing on those three digits by the triple root at each exact level. Its mod-three degree is only two: the cubic coefficient of U is a unit; higher terms are divisible by nine when the physical scale k≥2, and at k=1 the fourth Hasse coefficient of the primitive outer read is zero modulo three because the global reduction is constant plus the cube of (T−r)P. This is impossible.

## Simultaneous integral equality has an exact finite obstruction

If both reads are integral, the nine digits are distinct by their chart-mark pairs. The three normalized outer levels t_i are distinct (otherwise the same three outer roots would be assigned different chart-2 labels), and each fiber of the normalized outer cubic U is irreducible in F₉ since Frobenius squared cycles its three chart-4 labels. The chart-2 read X has degree at most five and is constant on each three-root fiber. Divide it by the monic U to get X=A(Z)U+B(Z) with deg A,deg B≤2. On each fiber A(Z)t_i+B(Z) is constant modulo U−t_i. Comparing two levels shows A and B must be constants. Thus X is cubic and affine in U.

The chart-4 polynomial Y has degree at most five. The exact replay below uses the same division Y=A(Z)U+B(Z) but allows all quadratic A and B. On each irreducible fiber its value modulo U−t is one of the three roots of H₄ inside that cubic quotient field. Two distinct fibers determine A,B uniquely by subtraction; test the third. The chart-2 affine constraint only permits level triples affinely equivalent to its label set. Over 76 monic outer cubics with at least three missing levels and 144 candidate level triples, there are 72 admissible Y, **all cubic**. For every admissible case compare the chart-4 cubic lead to the unique chart-2 slope; the former is its negative, as in the [cubic F₉ test](./cauchy_pollock_sextuple_surplus_first_digit_20261212.md#exact-f₉-quotient-replay).

The deeper primitive reduction can have order at most four (degree cap eleven). Since that reader's cleared reduction is cubic, its depth is strictly below 4k if its primitive order is four, and exactly 3k if its order is three. Thus **both** depths are below 4k. In each normalized integral read the quartic term is divisible by three and all terms of order ≥5 by nine. The opposite cubic leads and the nine distinct marked points now give exactly the [cubic mod-nine contradiction](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md): in the common linear coordinate the two cubic compositions have a sum of degree at most eight with forced degree-eight coefficient 6, yet vanish at nine unit-separated points.

## The only orientation

Therefore only chart 4 is integral. The still-nonintegral chart 2 forces all occupied digits into one orbit as above. A single digit cannot display all integral chart-4 marks; the orbit has length three. Chart 2 is simple there, one point from each exact outer at each digit, and chart 4 is constant on each triple. Its integral reduction J is pure cubic: the derivative would otherwise have at least six roots counted with multiplicity on a degree-four-or-smaller derivative, since J minus its label has a triple root at each digit. The divided derivative J'/3 vanishes on the three digits and has a unit quadratic coefficient.

If chart 4 has primitive order four, its depth b₄ is below 4k (otherwise reduction has degree four). At b₄≤4k−2 the quartic and higher coefficients are divisible by nine, making J'/3 degree two modulo three. Thus b₄=4k−1. If chart 4 has primitive order three, then b₄=3k, and the same argument works for k≥2. Only k=1 remains in that case. At the three digits, comparison to the unit outer derivative also shows that all exact outer separations have valuation 3k+b₂−w₂, where w₂ is the cleared nonconstant valuation of chart 2. This is a common marked valuation, not a sufficiency condition.

## Exact F₉ replay

```js
const C=Array.from({length:9},(_,i)=>i),add=(x,y)=>(x%3+y%3)%3+3*((x/3|0)+(y/3|0))%9,neg=x=>add(x,x),mul=(x,y)=>(x%3*(y%3)+2*(x/3|0)*(y/3|0))%3+3*((x%3*(y/3|0)+(x/3|0)*(y%3))%3),pow=(x,n)=>{let z=1;for(;n;n--)z=mul(z,x);return z},plus=(x,y)=>x.map((v,i)=>add(v,y[i])), scale=(x,c)=>x.map(v=>mul(v,c));
const triples=[];for(const a of C)for(const b of C)for(const c of C)triples.push([a,b,c]);
const L=C.filter(x=>add(add(pow(x,3),neg(pow(x,2))),2)===0), hist={}, examples={};let badLead=0;let uCount=0,pCount=0;
for(const a of C)for(const b of C){
 const U=z=>add(pow(z,3),add(mul(a,pow(z,2)),mul(b,z)));
 const miss=C.filter(t=>!C.some(z=>U(z)===t)); if(miss.length<3)continue;
 ++uCount;const bank={},mulq={};
 for(const t of miss){
  const prod=(x,y)=>{const q=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)q[i+j]=add(q[i+j],mul(x[i],y[j]));for(let i=4;i>=3;i--){q[i-3]=add(q[i-3],mul(t,q[i]));q[i-2]=add(q[i-2],mul(neg(b),q[i]));q[i-1]=add(q[i-1],mul(neg(a),q[i]));}return q.slice(0,3);};
  bank[t]=triples.filter(y=>{const y2=prod(y,y),z=prod(y2,y);return plus(plus(z,scale(y2,2)),[1,0,0]).every(v=>!v)});
 }
 for(let i=0;i<miss.length;i++)for(let j=i+1;j<miss.length;j++)for(let l=j+1;l<miss.length;l++){
  const t=miss[i],v=miss[j],w=miss[l];
  const slopes=C.slice(1).filter(A=>C.some(H=>[t,v,w].every(s=>L.includes(add(mul(A,s),H)))));if(!slopes.length)continue;++pCount;
  for(const y of bank[t])for(const z of bank[v]){
   const A=scale(plus(z,scale(y,2)),pow(add(v,neg(t)),7));
   const B=plus(y,scale(A,neg(t)));
   const q=plus(B,scale(A,w));
   if(bank[w].some(k=>k.every((x,i)=>x===q[i]))){
    const deg=A[2]?5:A[1]?4:A[0]?3:B[2]?2:B[1]?1:0;
    if(deg===3&&!slopes.every(s=>A[0]===neg(s)))++badLead;hist[deg]=(hist[deg]??0)+1;examples[deg]??={a,b,t,v,w,A,B,slopes};
   }
  }
 }
}
console.log({uCount,pCount,hist,badLead,examples});
```

The physical grouping is essential; nine points from unrelated lifts would not supply three compatible cubic quotient fields. Contemporary same-section and polarization comparisons motivate preserving that grouping, not treating this exact finite test as a global gluing theorem. This continues the same archival session.
