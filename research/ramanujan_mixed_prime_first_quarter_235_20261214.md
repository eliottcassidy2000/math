# First quarter cost of the 2,3,5 mixed-sheet bank

**Exact finite classification:** the first odd quarter cost is **45H/4**, or 1,350 base sites as H=120. The footprint is unique up to sign. Through 47H/4 the only other odd quarter is the [previous witness at 47H/4](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md).

With unit checkerboard B and weighted shift T_p, the first footprint is **−4B−T₂B−T₃B−T₅B**. Layers (2-exponent), rows (3-exponent), columns (5-exponent):
```
-4 -1  5      2  3 -5      2 -2 0
 1  4 -5      1 -6  5     -2  2 0
 3 -3  0     -3  3  0      0  0 0
```
It satisfies the divisibility and line equations and the maximum-prefix numerator is 90. The [exact norm and finite core bounds](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md) certify actual realizability.

**Exhaustiveness.** To contribute an odd quarter, a block needs all three axes high; binary axes strip off, leaving at worst half-integers. A nonunit block has prime-free b≥7, so cannot have a high 5-axis under budget (minimum 5b), nor accompany a quarter block (at least 7+5). In b=1 the depth bounds give levels 0…4, 0…3, 0…2. Denote the 5-planes by U, −U−5V, 5V; U,V are balanced and divisible along axes 2,3. The 5-direction alone costs (||U||₁+5||V||₁)/4. Nonzero V must have at least four nonzero entries, as each occupied column and row contains a second nonzero entry. Hence ||U||₁≤27 and ||V||₁≤9. In the enumeration below the first row is forced by the other rows and the first entry in each row is forced by that row sum. Pruning uses triangle inequalities. This lifts the [two-sheet signed-column argument](https://github.com/eliottcassidy2000/math/blob/58034abbe9ea96569115f1c9ef823ffec1d801ff/research/ramanujan_mixed_prime_first_fraction_all_pairs_20261214.md) to a bounded bank of balanced planes instead of just counting occupied sites.

```js
function mat(cap,I=5,J=4){
const out=[], L=a=>a.reduce((s,v)=>s+Math.abs(v),0);
const rows=Array.from({length:I},(_,i)=>{let r=[];const f=(a,s,c,j)=>{if(j===J){let d=2**Math.max(i-1,0);if(s%d===0&&c+Math.abs(s)<=cap)r.push([[-s,...a],c+Math.abs(s)]);return;}let d=2**Math.max(i-1,0)*3**Math.max(j-1,0);for(let x=-Math.floor((cap-c)/d)*d;x<=cap-c;x+=d){if(c+Math.abs(x)+Math.abs(s+x)<=cap)f([...a,x],s+x,c+Math.abs(x),j+1)}};
f([],0,0,1);return r;});
const g=(i,rs,s,c)=>{
if(i===0){out.push({A:[s.map(x=>-x),...rs],m:c+L(s)});return;}
for(const [a,d] of rows[i]){if(c+d>cap)continue;const ss=s.map((v,j)=>v+a[j]);if(c+d+L(ss)<=cap)g(i-1,[a,...rs],ss,c+d)}
};
g(I-1,[],Array(J).fill(0),0);return out;
}
const U=mat(27), V=mat(9), hits={}; let checked=0;
for(const X of U)for(const Y of V){
  if(!Y.m||X.m+5*Y.m>47)continue;
  const A=X.A.map((row,i)=>row.map((x,j)=>[x,-x-5*Y.A[i][j],5*Y.A[i][j]]));
  let n=0;
  for(let i=0;i<5;i++)for(let j=0;j<4;j++)for(let k=0;k<3;k++){
    const x=A[i][j][k];
    const a=A.slice(0,i).reduce((s,t)=>s+t[j][k],0);
    const b=A[i].slice(0,j).reduce((s,t)=>s+t[k],0);
    const c=A[i][j].slice(0,k).reduce((s,t)=>s+t[k],0);
    n+=Math.max(...[a,b,c].map(v=>Math.abs(v)+Math.abs(v+x)));
  }
  checked++;
  if(n<=94&&n%4===2) (hits[n]??=[]).push(A);
}
console.log(U.length,V.length,checked,Object.entries(hits).map(([n,a])=>[n,a.length]));
// 331 11 686 [ [ '90', 2 ], [ '94', 2 ] ]
```
