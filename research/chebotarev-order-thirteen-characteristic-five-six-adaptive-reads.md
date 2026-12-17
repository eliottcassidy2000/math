# Six adaptive reads at order 13 in characteristic five

At order 13 in characteristic five, every fixed six-slot schedule has a colliding quartet, as in [Euler's exception census](https://github.com/eliottcassidy2000/math/blob/2bad5dc536b141ead54f0390873c7b0978c8896a/research/chebotarev-marked-orbit-four-point-exceptions-orders-5-through-23.md). Nonetheless six adaptive reads are optimal for one arbitrary bad point, with only the last choice adaptive. This extends the [characteristic-23 feedback repair](https://github.com/eliottcassidy2000/math/blob/5f4329bd41c734864283fa55ec99e9c80ec321d3/research/chebotarev-order-eleven-characteristic23-six-adaptive-one-error-reads.md) to a nonsplit torus in F₂₅, and to any finite extension of F₂₅.

## Protocol over F₂₅

Write a+b√2 as the code a+5b, with a,b in {0,1,2,3,4}; write infinity as 25. Query fixed slots **0,1,2,5,10** and choose the last slot from **3 or 4**.

* If two of the first three reports agree, ignore both: their singleton j is correct, as are 5 and 10. Use slot 3 for every j; the quartet j,5,10,3 is good.
* Otherwise normalize the first three reports to (0,1,∞). Let (r,t) be the normalized outputs of times 5 and 10. If only one class can explain the five outputs with at most one error, stop. If not, read slot 4 precisely on this list; otherwise read slot 3:
```
(6,2), (7,15), (7,20), (9,7), (10,16), (11,10),
(15,11), (16,15), (21,2), (22,5), (22,10), (24,22).
```
The replay gives 420 initial chart/class candidates with distinct early outputs and 464 possible normalized (r,t)'s: 244 finish in five reads, 208 use slot 3, and 12 use slot 4. Exhaust over all six inverse classes, not over coefficients of an unknown field polynomial.

## Why it extends

An order-13 projective element of characteristic five is semisimple; each inverse ratio class has a representative defined over F₂₅, since 25≡−1 mod 13. The six model orbits used below are the nonfixed orbit of zero for powers 1 through 6 of g(x)=−1/(x+1+√2). The thirteen distinct points and g¹³(0)=0 certify projective order 13: g¹³ fixes thirteen points and hence is the identity. Over any finite extension of F₂₅, a projective element of order 13 in an inverse class is conjugate over that extension to the representative: choose the unique determinant-one lift of odd order and use the common separable characteristic polynomial. The projective centralizer is transitive on the nonfixed points over the observation field, so the model permits arbitrary nonfixed initial points. Indeed in the split case the centralizer scales coordinates with fixed points 0,∞; in the nonsplit case the multiplication action of the quadratic field modulo scalar units is regular on the base projective line.

Therefore the honest orbit lies in a projective F₂₅-subline of the observation line. Three distinct points determine such a subline uniquely: normalize them to (0,1,∞); any chart change fixing that ordered triple is the identity. Among the five reports there is a unique subline containing four distinct reports, because any two candidate sets of four indices intersect in three with distinct values. Find the subline with any triple normalization. If all reporters lie there, run the F₂₅ protocol in that chosen chart. If one report lies outside it, the lie is located and spent; query slot 3. Delete the erroneous slot and use the four good indices certified by the replay. This covers wrong reports valued outside F₂₅ without asserting that their normalized values satisfy the small-field table.

Five cannot suffice even adaptively: follow honest answers for four reads; a different class can match the first three outputs by a projectivity; then output that alternative's value at the fifth address. Both classes explain the same transcript with at most one error. Conversely no fixed six slots suffice: the replay checks all six-sets against their ambiguous quartets. It thus separates fixed from adaptive queries over every F₂₅ extension, not just over the smallest field.

## Exact replay

```js
const p=5,q=25,L=13;
const mod=x=>((x%5)+5)%5;
const add=(x,y)=>mod(x%5+y%5)+5*mod(Math.floor(x/5)+Math.floor(y/5));
const neg=x=>mod(-(x%5))+5*mod(-Math.floor(x/5)), sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{let a=x%5,b=x/5|0,c=y%5,d=y/5|0;return mod(a*c+2*b*d)+5*mod(a*d+b*c);};
const inv=x=>{for(let j=1;j<q;j++)if(mul(x,j)===1)return j;throw x;};
const det=(a,b)=>a===q?(b===q?0:1):b===q?4:sub(a,b);
function norm(x,a,b,c){if(x===c)return q;return mul(mul(det(x,a),det(b,c)),inv(mul(det(x,c),det(b,a))));}
function denorm(y,a,b,c){for(let x=0;x<=q;x++)if(norm(x,a,b,c)===y)return x;throw y;}
function orb(t){let x=0,s=[];for(let i=0;i<L;i++){s.push(x);x=x===q?0:add(x,t)===0?q:neg(inv(add(x,t)));}return x===0&&new Set(s).size===L?s:null;}
let t=0,s;for(;t<q;t++)if(s=orb(t))break;
const S=Array.from({length:6},(_,i)=>s.map((_,j)=>s[(i+1)*j%L]));
function cases(idx){const out=[];for(let c=0;c<S.length;c++){const s=S[c],base=s.map(x=>norm(x,...idx.map(i=>s[i])));for(let i=0;i<3;i++)for(let r=0;r<=q;r++){const a=[0,1,q],e=+(r!==a[i]);if(!e&&i!==0)continue;a[i]=r;if(new Set(a).size<3)continue;out.push({c,e,s:base.map(y=>denorm(y,...a))});}}return out;}
function step(s,i,r){return s.flatMap(x=>{const e=x.e+(x.s[i]!==r);return e<=1?[{...x,e}]:[]});}
const classes=s=>new Set(s.map(x=>x.c)).size;
const F=[0,1,2,5,10],ss=cases(F.slice(0,3)),stats=[0,0,0],ex=[];
function good(J){return new Set(S.map(s=>norm(s[J[3]],s[J[0]],s[J[1]],s[J[2]]))).size===6;}
for(let r=0;r<=q;r++)for(let t=0;t<=q;t++){
 const b=step(step(ss,5,r),10,t);
 if(!b.length)continue;
 if(classes(b)===1){stats[0]++;continue;}
 const can=j=>Array.from({length:q+1},(_,z)=>classes(step(b,j,z))).every(x=>x<=1);
 if(can(3))stats[1]++;
 else if(can(4)){stats[2]++;ex.push([r,t]);}
 else throw [r,t];
}
for(let j=0;j<3;j++)if(!good([j,5,10,3]))throw j;
for(const i of F){
 const J=[...F.filter(j=>j!==i),3];
 if(!J.some(k=>good(J.filter(l=>k!==l))))throw i;
}
const sets=Array.from({length:8192},(_,i)=>[...Array(13).keys()].filter(j=>i>>j&1));
const bad=sets.filter(j=>j.length===4&&!good(j));
if(sets.some(j=>j.length===6&&!bad.some(b=>b.every(x=>j.includes(x)))))throw "fixed-six alias";
console.log(ss.length,stats,ex,bad.length);
```

This reads marked points, not ordinary splitting types. It is not a claim about any particular realization of an order-13 Chebotarev class.
