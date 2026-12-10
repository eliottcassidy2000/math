# Erdős #7: a double at both 5 and 7 forces a specific six-extra chart

**PROVED.** In the shallow ternary branch ($v_3(Q)\le2$), let a live ternary leaf have exactly six extra labels and two extras each at cofactors 5 and 7, as in the [previous activation matrix](erdos7_six_extra_double_five_and_seven_erdos_20261210.md). Then the last two extras are **both at 35**. All three distinct mod-35 labels (primary and extras) must lie in the surviving $2\times4$ first-digit grid and in its **same mod-5 row**. The primary mod-25 label must lie in the other row, and a primary mod-49 label must meet the grid. No restrictions are placed on higher 5- or 7-adic depths. This is a necessary placement theorem, not a realization or a solution to [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7); the six-extra case with only one extra at 7 is not asserted here.

## The reference and the two remaining slots

Remove all three pure mod-5 and all three pure mod-7 classes. Write $C_5,C_7$ for their complements of Haar sizes $2/5,4/7$, and $J=8/35$ for the grid mass. Condition product Haar on these two full coordinates and distort only at later primes, keeping one label per **original** cofactor. The [baseline certificate](erdos7_no_five_extra_leaf_erdos_20261210.md) bounds the late-primary mass by $.456$. Without the last two extras the smooth rules leave absolute mass at least $B=3/20$ in the grid: subtract deeper pure powers on each axis (costs $1/20,1/42$), multiply, and subtract the mixed reciprocal sum $1/24$. One extra smooth cofactor costs at most $1/35$ in that absolute estimate. For pure 25 the marginal cost is at most $(4/7-1/42)/25=23/1050$; other pure 5-powers cost less. For pure 7-powers the cost is at most $(2/5-1/20)/49=1/140$. A mixed cofactor other than 35 has modulus at least 175 and thus costs less than $1/140$.

The extra nonsmooth labels have conditional mass at most $w(11)=10/77$, and at most $w(11)/2$ when composite. Indeed a composite involving 5 or 7 has additional early cap at most $1/2$ (a first-digit 5-class) or $1/4$ (a first-digit 7-class), while a composite supported on later primes has weight at most the maximum at 143. These bounds use the conditional class caps after each stage; full early marginals are unchanged.

* If both unassigned labels are nonsmooth, $B/J=21/32$ and $.456+(3/2)w(11)<21/32$, so both are pure primes. The only possibilities are $(11,11),(11,13),(11,17),(11,19),(13,13)$: all others are bounded by $(11,23)$ or $(13,17)$ in summed weight.
* If there is one smooth and one nonsmooth, the baseline smooth survivor is at least $(B-1/35)/J=17/32$. Even $.456+w(19)<17/32$, so the nonsmooth label is a prime in $\{11,13,17\}$.
* If both are smooth, the preceding marginal costs exclude all but $(25,35)$ and $(35,35)$. Two 25s cost at most $46/1050$; 35 with any smooth label other than 25 or 35 costs at most $1/35+1/140$. Both are too small to leave room for late coverage of $.456$.

The prime comparisons do not assume global monotonicity of the distortion weights across jumps: for $p\ge23$ they are at most $w(23)$, and for $p\ge19$ at most $w(19)$, by the explicit threshold ranges.

## Dispose of all later-prime extras by moving those exact axes to the reference

For each remaining pure-prime extra of modulus $p$, add $p$ to the reference. Remove its primary and extra pure first-digit classes, leaving proportion $(p-1-b_p)/p$ where $b_p$ is the number of extras at $p$. All other primes are processed in increasing order **after** these reference axes. The comparison in [Dai–Li–Li–Yi, Theorem 2.6](https://arxiv.org/html/2611.15110v1#S2.SS2) uses the prescribed coordinate order, not the numeric order for the finitely many seed coordinates. Every distorted stage still has at most one primary per original cofactor; all seeds precede it. The same Rosser tail applies because all seed primes are below the cutoff.

For reference primes $E$, with retained Haar fractions $c_p$, remove all pure higher powers, including an extra if it is a pure early power. The surviving axis fractions $x_p$ lie in $[c_p-1/(p(p-1))-e_p,c_p]$, where $e_p$ is the reciprocal of that extra if any. A mixed primary with support $S$ costs at most its reciprocal multiplied by $\prod_{p\notin S} x_p$, because those coordinates still need to lie in the pure survivors. Thus a lower bound on smooth survival is
$$
\frac{\prod_p x_p
-\sum_{S\subseteq E,\ |S|\ge2}\prod_{p\in S}(p-1)^{-1}\prod_{p\notin S}x_p
-\text{mixed-extra charge}}{\prod_p c_p}.
$$
This expression is multi-affine in $x$, so every minimum is bounded by its vertex values. A pure extra on 5 or 7 can use $e_5=1/25$ or $e_7=1/49$; a mixed extra costs at most $(1/35)\prod_{p\notin\{5,7\}}x_p$.

The exact replay verifies that both-pure late-primary bounds are below $.412,.332,.356,.363,.424$ respectively in the five listed pairs, with every smooth survivor above its bound. For the one-smooth cases the late-primary bounds are below $.392,.410,.430$ respectively; again all three smooth choices beat their bound. No extra remains at any distorted prime. Thus these branches cannot cover.

## Resolve the smooth choices and locate the remaining 35 labels

For $(25,35)$, incorporate the mod-25 extra into the reference itself. This leaves $9/25$ at 5; if the extra was already outside $C_5$, remove an arbitrary mod-25 class within $C_5$ instead, which restricts a domain that a cover still must cover. The smooth survivor is at least
$$
\frac{(9/25-1/20)(4/7-1/42)-1/24-1/35}{(9/25)(4/7)} > .483 .
$$
With the explicit tuned thresholds in the replay the late-primary mass is below $.475$. Therefore this pair is impossible.

For $(35,35)$ the corresponding tuned late bound on the original grid is below $.434$. If at most two of the three mod-35 labels hit the grid, the remaining first-digit cells have absolute mass at least $6/35$. The pure deep costs are at most $(1/20)(4/7)$ and $(1/42)(2/5)$, and the remaining mixed smooth cost is at most $1/24-1/35$. This already leaves more than $.434$ after normalization, so all three labels hit distinct cells.

Suppose the two rows left by those deletions have sizes 3 and 2. Write $x_r$ for the absolute mass removed by deeper pure 5-rules in row $r$ and $y_c$ for the analogous 7-rules in column $c$. Their totals are at most $1/20,1/42$. The residual pure survivor after deleting the three cells is the sum of $(1/5-x_r)(1/7-y_c)$ over the five surviving cells. Its minimum over the two axis simplices occurs at vertices. The loss from putting the whole charge in row $r$ and column $c$ is
$$
\frac{\#\text{cells in }r}{20\cdot7}+
\frac{\#\text{cells in }c}{42\cdot5}-
\frac{{\bf1}_{(r,c)\text{ survives}}}{20\cdot42}.
$$
The maximum is attained on the long row and a two-cell column: dropping either count costs more than the refund for overlap. Subtracting this maximum and $1/24-1/35$ leaves conditional mass $7/16=.4375>.434$. Consequently the surviving row sizes are 4 and 1. Equivalently all three mod-35 labels hit the same 5-row.

If the single mod-25 primary did not hit the four-cell row, the pure-5 loss would be at most $1/(25\cdot7)+(1/100)(4/7)$, since the further powers sum to $1/100$. Even charging the full pure-7 and mixed losses separately then beats the late bound. Likewise, if no mod-49 primary hit the grid, the pure-7 loss would be at most $(2/5)/(49\cdot6)$, with full pure-5 and mixed losses still insufficient. This gives both deeper placements.

## Exact replay

The first block checks the bank comparisons, the multi-affine vertices and the final grid margins. The second is the [previous downward-state, upward-moment replay](erdos7_no_five_extra_leaf_erdos_20261210.md), with the reference axes parameterized. Each thousandth reference fraction is rounded **down**; the density cap increases. All seed primes are processed exactly once, before the unseeded primes. Beyond $10^5$ use threshold $1/2$ and the same [Rosser bound, Lemma 2.10](https://arxiv.org/html/2611.15110v1#S2.SS3), initialized by the full third-moment bound computed with those seeds and the listed thresholds.

```js
const f=(a,b=1)=>[BigInt(a),BigInt(b)], O=f(1), Z=f(0);
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-b*c, prod=A=>A.reduce(mul,O);
const check=(x,y,key)=>{if(cmp(x,y)<=0n)throw Error(key);};
const c5=f(2,5),c7=f(4,7),J=mul(c5,c7),B=f(3,20),late=f(456,1000);
const v=p=>f(10,7*p);
const comp=f(100,49*143);
check(div(B,J),add(late,add(v(11),mul(v(11),f(1,2)))),"one nonsmooth composite");
check(div(sub(B,f(1,35)),J),add(late,v(19)),"one smooth, large prime");
for(const [p,q] of [[11,23],[13,17],[17,17]]){
 check(div(B,J),add(late,add(v(p),v(q))),"two pure prime upper cutoff");
}
for(const w of [f(2*23,1050),add(f(1,35),f(1,140))])
 check(div(sub(B,w),J),late,"two smooth pruning");
const pureBounds=[412,332,356,363,424];
const oneBounds=[392,410,430];
function smooth(P,smoothCase,limit){
 const E=[5,7,...new Set(P)], n=E.length;
 const cap=E.map((p,i)=>i===0?c5:i===1?c7:f(p-1-P.filter(q=>q===p).length,p));
 const d=E.map((p,i)=>add(f(1,p*(p-1)),(i===0&&smoothCase===25||i===1&&smoothCase===49)?f(1,smoothCase):Z));
 for(let k=0;k<(1<<n);k++){
  const x=cap.map((c,i)=>k>>i&1?sub(c,d[i]):c);
  let R=prod(x);
  for(let S=1;S<(1<<n);S++)if(S&(S-1))R=sub(R,prod(E.map((p,i)=>S>>i&1?f(1,p-1):x[i])));
  if(smoothCase===35)R=sub(R,mul(f(1,35),prod(x.slice(2))));
  check(div(R,prod(cap)),f(limit,1000),["smooth references",P,smoothCase,k]);
 }
}
[[11,11],[11,13],[11,17],[11,19],[13,13]].forEach((P,i)=>smooth(P,0,pureBounds[i]));
[11,13,17].forEach((p,i)=>[25,35,49].forEach(q=>smooth([p],q,oneBounds[i])));
const mixed=sub(f(1,24),f(1,35));
const floor=(cells,A,B)=>div(sub(sub(sub(f(cells,35),A),B),mixed),J);
check(floor(6,f(4,140),f(2,210)),late,"fewer 35 cells");
for(const [hi,lo] of [[4,1],[3,2]]){
 const A=add(f(lo,175),f(hi,700));
 check(floor(5,A,f(2,210)),late,"mod25 must hit the longer row");
}
console.log("exact bank and early-grid screens passed");
const tuned=f(434,1000);
const balanced=div(sub(sub(f(5,35),sub(add(f(3,140),f(2,210)),f(1,840))),mixed),J);
if(cmp(balanced,f(7,16))!==0n)throw Error("balanced survivor");
check(balanced,tuned,"balanced survivor");
check(floor(5,f(4,140),f(2,1470)),tuned,"mod49 must hit");
const c5new=f(9,25);
check(div(sub(sub(mul(sub(c5new,f(1,20)),sub(c7,f(1,42))),f(1,24)),f(1,35)),mul(c5new,c7)),f(475,1000),"25 and 35");

```

```js
function run(A,tuned=false){
const Y=100000,M=4096,E=10,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++) if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const J=primes.length,b=BigInt(J-1);
if(J!==9592||11n**9n>=b*4n**9n)throw Error('prime count or log bound');
const cd=(n,d)=>(n+d-1n)/d;
const table={11:200,13:325,17:245,19:245,23:275,29:275,31:275,37:255,43:300,53:310,73:330,97:330,149:325,257:300};
const hfun=p=>tuned?(table[p]??(p<1000?300:245)):p===5?250:p<25?300:p<100?330:400;
let V=new Map([[1,W]]),m1=W,m3=W,total=0n;
for(const pp of [...Object.keys(A).map(Number),...primes.filter(p=>p>=5&&A[p]===undefined)]){
 const p=BigInt(pp), h=BigInt(hfun(pp)), lossC=1000n-h, c=A[pp]??lossC, s=p-1n;
 let k1=0n,k3=0n,sc=0n;
 for(const [d,w] of V){const x=BigInt(d),v=1000n*x-h*s;
   k1+=x*w;k3+=x*x*x*w;if(v>0n)sc+=v*w;
 }
 if(k1>m1||k3>m3)throw Error('moments');
 const a=cd((m1-k1)*1000n,c*s),
       z=cd((m3-k3)*4000000000n,27n*c*h*h*s**3n);
 if(A[pp]===undefined) total+=cd(sc,c*s)+(a<z?a:z);
 const D=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map();
 for(const [d,w] of V)for(let j=0;j<=E;j++){
   const k=d*(1+j);if(k<=M)N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,v])=>v>=D).map(([k,v])=>[k,v/D]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return total+tail;
}

const rows=[
 [[11,11],false,412],[[11,13],false,332],[[11,17],false,356],[[11,19],false,363],[[13,13],false,424],
 [[11],false,392],[[13],false,410],[[17],false,430],
 [[],true,475,360],[[],true,434,400],
];
const W=10n**24n;
for(const [P,tuned,upper,G5] of rows){
 const A={5:BigInt(G5??400),7:571n};
 for(const p of new Set(P))A[p]=BigInt(Math.floor(1000*(p-1-P.filter(q=>q===p).length)/p));
 const v=run(A,tuned);
 if(v*1000n>=BigInt(upper)*W)throw Error(["loss bound",P,tuned,G5].join(":"));
 console.log(P,tuned,G5??400,String(v));
}

```
