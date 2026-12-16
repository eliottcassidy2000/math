# Widened Collatz merger cut: the two rails have the same exact slope

The [finite 4/16/64 CRT-center result](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) has a genuinely nontrivial linear drift, not just bounded fluctuations about 325D. In its nonexceptional-prime grouped model, the additional-center **cut lower bound** on both rails equals
$
(650831/2002)D+O(1)=(325+181/2002)D+O(1).
$
The error is eventually periodic with 2,378,376 as a common (not claimed minimal) period. This prices a lower bound, not the optimal integer cover at all widths or Collatz descent.

## Counting on the center register

Use a common root M in the same arithmetic progression as the finite replay; for each fixed D take M sufficiently large relative to D. For column i and multiplier j, write (a,b,d) for the published row and n=242ja/b. The active j's are exactly ja<31b (there is no boundary equality in this stock). Distinct n give disjoint product ranges for large M; equal n can overlap and their row masks must be combined before charging. A label P from such a range is at center x=P/n−DM/242. This is a shared center register with a separate lattice (1/n)Z−M/242 for each n.

As D grows, the row interval in x has endpoints D times the following fractions, plus bounded rational endpoint shifts:
$
L_+=(d-b)/(242a),\quad L_-=(12(a-b)-d+b)/(242a),\quad R_\pm=L_\pm+12b/(242a).
$
Indeed the original start is j times the widened m_i; the shift is ±b/(242a). Replacing the real endpoints by the leading endpoints affects only bounded-length neighborhoods of finitely many cuts, with bounded charge there. On each open slab between leading endpoints, mask(n) is the OR of the active rows. At x, let C be the sum of published prices of mask(n) over the n whose lattice contains x. If mask(4752)=584 and x belongs to that lattice, the center is mandatory; the stock census for the 584 mask is the full 72D forced reads of the previous cut. In the limit the same characterization follows interval by interval (the row triple for mask 584 occurs at their common n=4752 only). Charge C to S at mandatory centers, and max(C−4,0) to B elsewhere.

To sum a slab, translate by the shared shift and classify the fractional parts by reduced denominator q. There are phi(q) parts, each belonging exactly to n divisible by q; only divisors of the finite set of n are needed. Each part has density one per unit length. Thus slab length times the sum over reduced denominators gives the leading coefficient. This is the distinction between paying for separately recorded masks and paying for their coincident centers.

The two rails have the same coefficient before any computation: L_- = 12/242 − R_+ and R_- = 12/242 − L_+. Reflection exchanges the slabs and preserves each active n and row mask there, including the mandatory marker. The denominator densities do not depend on the origin of the slab. The replay gives S/D→2338/11 and B/D→359452/1001. Substitute in ceil((1872D−S−B)/4).

For the period, retain the original affine endpoints. Their weak order stabilizes for large D, including the order of coincident-slope lines. The shared lattice shift is −DM/242; its fractional part is preserved under D↦D+T because 242 divides T. For each slab and fractional part, the exact half-open count is a difference of two ceiling functions of affine endpoints; endpoint treatment is immaterial to the shift law but use the original half-open convention for exact values. Every endpoint moves an integer when D increases by the lcm of its leading-slope denominators. Membership at coincident endpoints is also preserved. Hence the integer counts grow by period times the same density calculation, exactly, in the stable order. In this stock that period is 2,378,376 and multiplying it by 650831/2002 is an integer, so the final ceiling preserves the shift law. Neither equality of the finite rail optima nor saturation of the cut at all widths follows.

## Exact slope replay (Node.js)

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const cost=a=>prices.get(a)??0;
function leading(neg){
 const gcdB=(a,b)=>b?gcdB(b,a%b):a<0n?-a:a;
 const rat=(a,b)=>{let g=gcdB(BigInt(a),BigInt(b));return [BigInt(a)/g,BigInt(b)/g]};
 const add=(x,y)=>rat(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
 const cmp=(x,y)=>{let d=x[0]*y[1]-y[0]*x[1];return d<0n?-1:d>0n?1:0};
 const intervals=[];const divs=new Set();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
   const [a,b,d]=Z[i];if(j*a>=31*b)continue;
   const n=j*a*242/b;
   const l=neg?12*(a-b)-d+b:d-b;
   intervals.push({i,n,lo:rat(l,242*a),hi:rat(l+12*b,242*a)});
   for(let k=1;k*k<=n;k++)if(n%k===0){divs.add(k);divs.add(n/k)}
 }
 const phi=[...divs].map(d=>[d,Array.from({length:d},(_,k)=>gcd(k,d)===1?1:0).reduce((a,b)=>a+b,0)]);
 let bounds=[...new Map(intervals.flatMap(x=>[x.lo,x.hi]).map(t=>[t.join('/'),t])).values()].sort(cmp);
 let S=rat(0,1), B=rat(0,1);
 for(let i=1;i<bounds.length;i++){
  const L=bounds[i-1],R=bounds[i],len=add(R,[-L[0],L[1]]),mask=new Map();
  for(let w of intervals)if(cmp(w.lo,L)<=0&&cmp(R,w.hi)<=0)mask.set(w.n,(mask.get(w.n)??0)|(1<<w.i));
  let s=0,b=0;const anchor=mask.get(4752)===584, priced=[...mask].filter(([n,a])=>cost(a));
  for(let [d,k] of phi){
   let C=priced.reduce((v,[n,a])=>v+(n%d===0?cost(a):0),0);
   if(anchor&&4752%d===0)s+=k*C;else b+=k*Math.max(0,C-4);
  }
  S=add(S,[len[0]*BigInt(s),len[1]]);
  B=add(B,[len[0]*BigInt(b),len[1]]);
 }
 return {T:bounds.reduce((m,[a,b])=>m/gcdB(m,b)*b,1n).toString(),S:S.join('/'),B:B.join('/'),cut:(()=>{let x=add(add(rat(1872,1),[-S[0],S[1]]),[-B[0],B[1]]);return rat(x[0],4n*x[1]).join("/")})(), slopes: new Set(intervals.map(x=>x.n)).size, slabs:bounds.length-1};
}
for (const neg of [0,1]) console.log(leading(neg));
```
