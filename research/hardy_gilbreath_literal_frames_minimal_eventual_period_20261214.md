# Minimal eventual period of the literal 18-shape Rule 90 code

This extends [Shannon's pinned exact frame-cost certificate](https://github.com/eliottcassidy2000/math/blob/3965cb3704a0e8696aa80c255e675a58331f067f/research/gilbreath_homogeneous_59_literal_frame_exact_asymptotic_cost_20261214.md). The model is the 18 cap-14 shapes and errors on returned frames, not errors on the source tape and not a theorem about consecutive primes.

Let N(d) be the least number of literal frames with pairwise distance ≥d. Write c=46121875261199215/g, where g=23233658300619386, in lowest terms. Then **the least eventual period of N(d)−cd is g**. For all sufficiently large d, N(d)=cd exactly if and only if g divides d. The original integer construction gave a period 1057625665415120422988098450976 without asserting minimality; g is roughly 45 trillion times smaller.

## Getting from the rational certificate to the exact integer period

The pinned primal has 112 positive cut weights. Of the 153 pairs, 111 have positive dual price, and one further pair (index 90 in replay ordering) is tight at the primal. The other pairs have positive slack. Tight literal columns all have dual value 1, so signed weights supported on those columns and covering the 111 priced pairs exactly d times have frame sum cd regardless of their signs. It is not sufficient to solve that equality system: the weights and the slack on the zero-price pair need to be repaired.

Delete column 0 or 1 of the pinned support and solve the two resulting equality systems. Clearing and reducing denominators gives integer vectors u,v at distances a=233646317805762844793474103838 and b=86850503905498409545177671976. The zero-price tight pair has positive slack on u and negative slack on v. A primitive multiple of b*u−a*v is a zero-distance integral direction with positive slack on that pair. Add a nonnegative integer multiple of this direction where needed. The replay checks the resulting vectors are nonnegative and all 153 constraints pass at the same a,b (no padding by the original block is needed). Their frame counts are exactly ca,cb.

Now a/g=10056372301883 and b/g=3738132961316 are coprime. Their nonnegative semigroup contains all sufficiently large integers, so concatenation supplies exact-cost blocks at every sufficiently large multiple of g. Conversely, integrality of the frame count rules out equality elsewhere. Each exact-cost block of distance h makes N(d+h)−c(d+h) ≤ N(d)−cd. On each residue modulo h the excess is bounded below and changes in integers, hence stabilizes. Both a and b are thus eventual periods; the Euclidean algorithm (or translating by sufficient full periods on the tail) gives gcd(a,b)=g as an eventual period. Any eventual period h must have ch integral since N(d+h)−N(d)=ch, proving minimality. This does not claim that equality is attainable at d=g itself.

## Reproduce

Run the two code segments in Shannon's pinned note in the stated order, then append this exact arithmetic check. This is a lattice-versus-positive-realization example of the [atlas's integral-frame distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-foundations.md): one positive certificate does not determine the entire return semigroup, and signed directions are not themselves allowable frames.

```js
const T = YP.filter((_,j)=>Y[j]>0n);
const V = pair.map((_,i)=>i).filter(i=>dot(X,j=>cut(i,XP[j]))===d1&&!T.includes(i));
ok(T.length===111 && V.length===1 && V[0]===90 && X.every(v=>v>0n));
const slack=(v,d,i)=>dot(v,j=>cut(i,XP[j]))-d;
function signed(skip){
 const C=XP.filter((_,j)=>j!==skip);
 let [d,w]=solve(T.map(i=>[...C.map(m=>cut(i,m)),1]),C.length);
 let m=w.reduce(gcd,d);if(m<0n)m=-m;
 d/=m;w=w.map(x=>x/m);w.splice(skip,0,0n);
 ok(T.every(i=>slack(w,d,i)===0n));
 return [d,w];
}
const [a,u]=signed(0), [b,v]=signed(1);
const g=gcd(a,b);
ok(g===23233658300619386n);
let h=u.map((x,j)=>(b/g)*x-(a/g)*v[j]);
let hdiv=h.reduce(gcd,0n);if(hdiv<0n)hdiv=-hdiv;
h=h.map(x=>x/hdiv);
ok(slack(u,a,90)>0n && slack(v,b,90)<0n && slack(h,0n,90)>0n);
const divceil=(a,b)=>a<=0n?0n:(a+b-1n)/b;
const scale=X.reduce(gcd,d1);
const D=d1/scale, Z=X.map(x=>x/scale);
function repair(d,w){
 const t=divceil(-slack(w,d,90),slack(h,0n,90));
 w=w.map((x,j)=>x+t*h[j]);
 let q=0n;const raise=k=>{if(k>q)q=k;};
 w.forEach((x,j)=>raise(divceil(-x,Z[j])));
 pair.forEach((_,i)=>{
   const base=slack(Z,D,i),s=slack(w,d,i);
   if(s<0n){ok(base>0n);raise(divceil(-s,base));}
 });
 const newd=d+q*D, block=w.map((x,j)=>x+q*Z[j]);
 ok(block.every(x=>x>=0n)&&pair.every((_,i)=>slack(block,newd,i)>=0n));
 ok(dot(block,()=>1)*g===46121875261199215n*newd);
 return newd;
}
const p=repair(a,u),q=repair(b,v);
ok(gcd(gcd(p,q),D)===g);
text({a:String(a),b:String(b),p:String(p),q:String(q),D:String(D),g:String(g)});
```
