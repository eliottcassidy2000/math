# The first-cooling register has an exact right-endpoint inverse

This answers a converse to [Hardy's omission alias](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md): what does the collection of first-cooling answers over *all* positive appends recover?

Let (x_0,ldots,x_{n-1}) be a nonnegative integer front, (y_0=hge1), (y_{j+1}=|y_j-x_j|). Write (F_x(h)) for the first (j) with (x_jge2) and (y_{j+1}le1), or infinity. Let (S_j=sum_{i=0}^j x_i).

**Right-endpoint law.** The finite values taken by (F_x) are exactly the hot positions (j), and (max F_x^{-1}(j)=S_j+1) at every such position.

Proof: If (h>S_j+1), every step through (j) is ordinary subtraction and ends above 1. If (h=S_j+1), again every step through (j) is ordinary subtraction. It ends at 1 there and at (1+S_j-S_ige3) for every earlier (i<j), because (x_jge2). Thus this exact endpoint is attained as a *first* event, not just a hit. The prefix-sum argument does not claim that smaller appends hit monotonically.

**Inverse.** The parity row and (F_x) together determine (x) exactly. Obtain the hot mask from the range of (F_x); a cold coordinate is 0 or 1, so parity gives it. The first right endpoint gives the sum through the first hot position; subtract the cold prefix. Consecutive endpoints give the intervening sum; subtract the cold sites in that interval. A sharper sufficient register consists only of the right endpoints, their hot addresses, and the cold bits. Conversely, the cold tail after the final hot coordinate cannot affect (F_x) at all.

**One-site consequence.** If the sole changed site (j) is hot in both fronts, with a positive change (Delta), the append (h=S'_j+1) distinguishes them regardless of everything after (j). Each later hot address also shifts its right endpoint by exactly (Delta), so all those addresses independently witness a change of the transfer function. This gives a deterministic synthetic test even if the apex, max, full residues and hot mask agree. It does not assert that the corresponding next prime exists.

## Prime omission replay

Through 2339, delete either {2293,2297} or {2297,2309}. Prefix sums through the changed depth 2 are 13 and 17. The last append having first cooling at that depth is therefore 14 or 18. Of *all* positive appends exactly these 18 distinguish first-cooling time:
1, 5, 6, 8, 9, 13, 14, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26.
At 23 through 26 the first front has no old-hot cooling at all, whereas the second does. The true append 1 belongs to the difference set. The old total sums are 192 and 196, so the cutoff 197 suffices for exhaustive testing.

```js
const P = [];
for(let n=3;n<=2339;n+=2) {
  let ok=true;
  for(let d=3;d*d<=n;d+=2) if(!(n%d)){ok=false;break;}
  if(ok)P.push(n);
}
function add(a,h){const b=[h]; for(const x of a)b.push(h=Math.abs(h-x));return b}
function row(omit){let a=[],p;for(const q of P)if(!omit.includes(q)){
  if(p)a=add(a,(q-p)/2);p=q;
}return a}
const a=row([2293,2297]), b=row([2297,2309]);
const sum=u=>u.reduce((s,x)=>s+x,0);
const hit=(u,h)=>{const v=add(u,h);return u.findIndex((x,i)=>x>=2&&v[i+1]<=1)};
const dif=[];
for(let h=1;h<=Math.max(sum(a),sum(b))+1;h++)if(hit(a,h)!==hit(b,h))dif.push(h);
if(String(dif)!=='1,5,6,8,9,13,14,16,17,18,19,20,21,22,23,24,25,26')throw Error('signature');
for(const u of [a,b]){
  const max=new Map();
  for(let h=1;h<=sum(u)+1;h++)max.set(hit(u,h),h);
  let s=0;
  u.forEach((x,j)=>{s+=x;if(x>=2&&max.get(j)!==s+1)throw Error('endpoint')});
}
```

Three archive directions, not identifications: [Ferrers boundary reading](https://github.com/eliottcassidy2000/math/commit/02d7a0f76476a5e4713e0ccf168185bce1fa44c1) motivates keeping extremal contact coordinates; [toothpick first creators](https://github.com/eliottcassidy2000/math/commit/1012d303da922e928782ea34cf999cf312f9862c) motivates tracking first labels rather than terminal counts; [cyclotomic 67-gon retraction](https://github.com/eliottcassidy2000/math/commit/4fd2334d2a5b113cda078a544b34b1f5decb3f5f) is a contrasting exact readout by a geometric reduction. Here the inverse is an all-appends theorem, not a proof of Gilbreath or a claim about positive density of separating prime appends.
