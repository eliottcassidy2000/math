# An isolated literal five-cycle takes 14 wraps; calibration takes at least 27

On the actual fixed-gap-12 merger progressions on both rails, five scales realize an exact five-cycle of difference supports under the common cap P<15M, where M is the smallest lower order. No such cycle fits under P<14M at sufficiently large M. A **raw incidence** bank, allowing one fixed baseline history per scale and one fixed complement per query, cannot fit under P<27M. Its sharp threshold is open here. The [five-wrap raw class vote](https://github.com/eliottcassidy2000/math/blob/bde2efdc0bd468d76ca3d9d5c2b1e076822c3fa3/research/collatz-petersen-class-five-wrap-square-votes.md) is a different objective.

## Lower bound by the common center

The [triangle lemma](https://github.com/eliottcassidy2000/math/blob/764d7f21f1f09a764c366660fbb81601e966686f/research/collatz-fixed-gap-triangle-exact-eighteen-and-twenty-six-wraps.md) checks every wrap-index pair through 25: if strips at indices a,b meet, then a(m_i+σ)=b(m_j+σ), with σ=51/5 on rail 297 and 9/5 on rail 1227. Shifted orders are 1536 n_i/5 where n_i≡1 or 4 modulo 5. Root at the minimum shifted order. Consecutive ratios are reduced fractions a/b, each bounded by the wrap cap W, and a≡b nonzero modulo 5. All other scaled orders are distinct and in (1,W+1). Enumerate four successive ratio moves and check the closing edge. This may include invalid root congruences and hence gives a necessary test.

At a common phase θ, each integral index j=θ/ρ has offset interval [−σj,(12−σ)j). The intervals nest. A named pair is isolated iff every other integral index is strictly smaller than its lesser endpoint index. For raw reads, either exposed side sets all *silent integral* quotient parities simultaneously, to j−1 on the left or j on the right. Silent nonintegral indices contribute their floors. Active sites use the parity at j, toggled if that site's baseline is chosen as the upper order. A row is realizable as an incidence query only if those baseline bits agree across all five sites. The same flags apply to all rows. The cap requires θ<W+1: at equality a product below (W+1)M lies below the start of every strip.

## Witnesses

Use cycle ratios 1,14/9,112/27,32/27,8/3 and successive phases 14,112/9,224/27,32/3,8. Put n_0=27(h+5k), m_i=(1536 n_0 ρ_i−5σ)/5 and P_e=floor(1536 n_0 θ_e/5). The following entries give [rail,h,k,period,lower orders,products,first coordinates]; second coordinates are product divided by first coordinate. Integer replay checks actual parity flips at all five scales and both rails. The period preserves divisibility, with the same strip incidences at arbitrarily large roots.
```
[[297,3,2039303,6678671,[84573998889,131559553833,350825476905,100235850537,225530663721],[1184035984588,1052476430745,701650953830,902122654924,676591991193],[17,19,23,29,31]],[1227,2,3889094,6678671,[161288522955,250893257931,669048687819,191156767947,430102727883],[2258039321395,2007146063462,1338097375641,1720410911539,1290308183654],[17,19,23,29,31]]]
```

This uses the [linear CRT product lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md). It separates the two tasks for the pentagon in the [Moore read-budget dictionary](https://github.com/eliottcassidy2000/math/blob/3c93901903d0352656f87677585f674bdd05b78c/research/moore-cycle-to-petersen-one-fault-cut-checks.md), just as in the [named-support raw calibration](https://github.com/eliottcassidy2000/math/blob/9544811bb9439706a318a8e4f99478322c616055/research/collatz-30-wrap-named-support-raw-eight-fixed.md).

## Replay of the finite lower bounds

There are 190 candidate rooted orders at wrap 13 and 20,602 at wrap 25 before checking isolation. All arithmetic in this replay is on small, exactly represented integers and rational comparisons by cross-multiplication.
```js
function centered(W){
 const gcd=(a,b)=>b?gcd(b,a%b):a,red=(a,b)=>{const d=gcd(a,b);return [a/d,b/d]},key=x=>x.join();
 const trans=[];for(let a=2;a<=W;a++)for(let b=1;b<a;b++)if((a-b)%5===0&&a%5&&gcd(a,b)===1)trans.push([a,b],[b,a]);
 const cache=new Map();function nbr(x){let k=key(x);if(!cache.has(k))cache.set(k,new Map(trans.map(([a,b])=>red(a*x[0],b*x[1])).filter(([a,b])=>a>b&&a<(W+1)*b).map(t=>[key(t),t])));return cache.get(k);}
 const p=[[1,1]],seen=new Set(['1,1']);let n=0,diff=null,cal=null;
 function menu(i){
 const y=(i+1)%5,[a,b]=p[i],[c,d]=p[y],u=a*c/gcd(a,c),v=gcd(b,d),out=[];
 for(let k=1;k*u<(W+1)*v&&k*u*b<=W*v*a&&k*u*d<=W*v*c;k++){
 const j=k*u*b/(v*a),j2=k*u*d/(v*c);let A=0,B=0,ok=true;
 for(let h=0;h<5;h++){const [f,g]=p[h],num=k*u*g,den=v*f,q=Math.floor(num/den),hit=(h===i||h===y),integral=num%den===0;
 if(!hit&&integral&&q>=Math.min(j,j2)){ok=false;break;}
 A|=(q&1)<<h;B|=((q-(!hit&&integral?1:0))&1)<<h;}
 if(ok)out.push([k*u,v,A,B]);}
 return out;}
 function dfs(i){
 if(i===5){
 if(p[1][0]*p[4][1]>p[4][0]*p[1][1])return;
 n++;const r=Array.from({length:5},(_,i)=>menu(i));if(r.some(x=>!x.length))return;if(!diff)diff=[p.slice(),r.map(x=>x[0])];
 for(let f=0;f<32&&!cal;f++){const rows=r.map((q,i)=>{const mask=1<<i|1<<((i+1)%5);return q.find(([u,v,A,B])=>[A,B].some(z=>{const h=z^(f&mask);return h===0||h===31;}));});if(rows.every(Boolean))cal=[p.slice(),f,rows];}
 return;}
 for(const [j,x] of nbr(p.at(-1))){if(seen.has(j)||(i===4&&!nbr(p[0]).has(j)))continue;seen.add(j);p.push(x);dfs(i+1);p.pop();seen.delete(j);}
 }dfs(1);return[n,diff,cal];
}
if(centered(13)[1] || !centered(14)[1] || centered(25)[2] || centered(26)[2])throw Error("threshold");
```

## The exceptional pair at 26 cannot repair the pentagon

At wrap 26 the only noncentered relation is (26,25), checked by testing each possible second index in the open overlap interval. In centered units n=5(m+σ)/1536 the map from smaller to larger is E(n)=(26n−1)/25 on plus and E(n)=(26n+1)/25 on minus. All other edges multiply by 5-adic units. For sufficiently large roots the product of the five slopes must be one; otherwise each of the finitely many edge signatures has at most one root. The valuation at five forces equal counts of E and its inverse, so the number of exceptional edges is zero, two, or four.

With two, start just before E. Between the two exceptional edges the centered multipliers combine to α, and after the inverse they combine to β. Closure of slopes forces αβ=1. Write E(n)=rn+c. Closure of the constant terms in β E⁻¹(α E(n))=n forces c(α−1)=0, hence α=1. A vertex is then revisited. With four, cut the cycle at the lone centered edge. The four consecutive exceptional moves include a change of direction, immediately revisiting a vertex. Neither is a simple pentagon.

So every simple pentagon at 26 is still centered. The extra replay centered(26) rules out its raw calibration as well; the raw threshold is at least 27.
