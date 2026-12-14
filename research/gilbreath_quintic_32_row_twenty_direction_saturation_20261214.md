# Saturated parity layers: 20 new quintic directions on 32 sites, exactly

The [32-site eight-direction construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6b850c8d073d3e46d0def67f48cc93f2b66e9a9b/cards/marked-ray-escape/lucas-quintic-four-to-six-directions.md) kept the marked quintic fixed at 16. Allowing its value to **double** instead gives a different 32-site profile. We prove the full maximum: at signed quintic 16 at most 8 new folded forms are possible, at signed quintic 32 exactly 20. Negating a seed normalizes the sign. In this note a new folded form is nonzero, not proportional to a seed, and counted modulo overall sign.

## General saturated marked moment, exact alphabet

Let t>=3 be odd, L=2^(t-1), and require all smaller odd moments to vanish, including mixed ones. Suppose the marked moment T equals the physical site count N=qL. Then the projection consists of q copies of every word in P={x: product x_i=1}. Indeed every sign product must be +1, and inversion gives multiplicity q. For an added column the folded sum h on each class is its sum over the q copies there.

The same character argument as [first-shell rigidity](https://github.com/eliottcassidy2000/math/blob/528d0cdf8d59740de7476282e324ffee72e9f9a5/research/gilbreath_odd_walsh_shell_minimal_rigidity_20261214.md) forces h=sum a_i x_i. Values are integers congruent to q modulo 2, so flipping two coordinates gives a_i±a_j integral; evaluation at all plus and odd t rule out the common half-integer case. Therefore the exact conditions are

    a in Z^t,  sum |a_i| <= q,  sum a_i == q (mod 2).

For the norm bound, the absolute maximum over the parity half equals that over the full sign cube, because t is odd and h is linear. Thus ||a||_1=max |h|<=q.

All candidates work *simultaneously*, not just one at a time. For each candidate select q signed coordinate functions totaling its coefficient vector: use |a_i| terms with the required sign and fill remaining slots by canceling pairs. Give the new column these q functions on the q copies. On each copy separately, any odd product of fewer than t named columns becomes, up to sign, a nonempty odd seed monomial of degree at most the number selected (repeated seed indices cancel in pairs). Its sum vanishes on that copy. Hence the entire bank satisfies the mixed tests.

Up to sign, the number of nonaxis forms is
    (1/2) Σ_{e<=q, e≡q mod 2} Σ_{j=2..min(t,e)} 2^j binom(t,j) binom(e-1,j-1).
Here e is the norm and j the support size. For q=2 the whole new alphabet is x_i±x_j with i<j. At t=5 this gives **20** simultaneously using two copies of 16 sites. On the first copy read x_i, on the second read ±x_j. This also works in every odd order t at saturated moment 2L with t(t-1) new forms.

## The other quintic shell cannot exceed 8

At N=32,T=16 there are exactly eight antipodal pairs to assign among 16 classes. For h=sum a_i x_i, the character formula gives |a_i|<=E_P|h|<=2. Coefficients are integers of odd sum. For each class x, the required number of added pairs is (|h(x)|-1)/2. Hence enumerate a_i in [-2,2] (positive first nonzero, support>=2, odd sum). Exactly 96 candidates use at most eight pairs, with sorted magnitude patterns 00012 (40), 00111 (40), 11111 (16). Enumerate the 490,314 weak compositions of eight into sixteen class capacities; count the forms covered by each. The maximum is eight even before testing the mixed constraints. There are twenty maximizing allocations, namely a single pair on each class of one fixed signed coordinate-pair equality (10 unordered coordinate pairs times two signs). The existing simultaneous eight-direction construction realizes one, and signed relabeling realizes the others. Thus at 32 sites the 20 new forms require the saturated shell, not just a different arrangement at the fixed mark. By the earlier sub-32 obstruction for four directions, **every count from four through twenty has minimum 32 sites** when the quintic is any nonzero value.

Compact replay of the upper bound:
```js
const P=[];
for(let x=0;x<32;x++){
 const a=Array.from({length:5},(_,j)=>x>>j&1?-1:1);
 if(a.reduce((p,q)=>p*q)===1)P.push(a);
}
const F=[];
function forms(a){
 if(a.length<5){for(let j=-2;j<=2;j++)forms([...a,j]);return;}
 if(!(a.find(x=>x)>0)||!(a.reduce((s,x)=>s+x,0)&1)||a.filter(Boolean).length<2)return;
 const p=P.map(x=>(Math.abs(a.reduce((s,v,j)=>s+v*x[j],0))-1)/2);
 if(p.reduce((a,b)=>a+b,0)<=8)
   F.push([1,2,3].map(h=>p.reduce((s,x,j)=>s+((x>=h)<<j),0)));
}
forms([]);
let c=0,best=0,winners=[];
function caps(left,j,A,B,C){
 if(j===16){
  if(left)return;
  c++;
  const n=F.filter(([a,b,c])=>(A&a)===a&&(B&b)===b&&(C&c)===c).length;
  if(n>best){best=n;winners=[];}
  if(n===best)winners.push([A,B,C]);
  return;
 }
 for(let d=0;d<=left;d++)caps(left-d,j+1,A|((d>=1)<<j),B|((d>=2)<<j),C|((d>=3)<<j));
}
caps(8,0,0,0,0);
const E=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])
 E.push(P.reduce((m,x,k)=>m|((x[i]===s*x[j])<<k),0));
if(F.length!==96||c!==490314||best!==8||winners.length!==20||
   !winners.every(([A,B,C])=>!B&&!C&&E.includes(A)))throw Error("count");
```

## Archive routes and application limits

- [Physical odd rotation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-physical-odd-rotation.md): copies of an orbit can pay for a joint equivariant mark. Here the replicated parity halves really are separate sites, making an integral alphabet possible without pretending the same site can be used twice.
- [Quadratic descent repair degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/quadratic-descent-repair-degree.md): an old obstruction can move when the integral carrier changes even if coarse compatibility tests do not. Doubling T rather than keeping T=16 is the essential change here.
- [Mod-nine exact chamber queries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-even-ternary-power-exact-reads-through-nine.md): equality of low answers keeps an integral budget underneath. Here the budget can be computed at every number of saturated sheets.

The 32-site arrangement is a symbolic Lucas cut example. It allows distinctly more marks across the two panels even though all singleton and cubic reads are identically zero. It does not show their realizability by a fixed prime-gap panel or establish the signed integer Gilbreath wall.
