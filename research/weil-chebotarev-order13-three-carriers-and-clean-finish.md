# Three live carriers and a clean finish at marked order 13

For the [marked order-13 decoder in characteristic five](https://github.com/eliottcassidy2000/math/blob/99650f844781ac0364b090de35724dff6dd92474/research/chebotarev-order13-characteristic5-eight-adaptive-two-errors.md), the eight-read result is known over F25. Its four-slot opening is shorter than the seven reads needed by the [general carrier-first transfer](https://github.com/eliottcassidy2000/math/blob/09ab87b2df75df8783ac8094a146d09cf85dd2a9/research/ramanujan-chebotarev-marked-projective-bank-extension-invariance.md). Here are two reductions and a sharp example for the extension-field problem. They do not decide the full eight-query optimum over extensions.

## Carrier multiplicity just before unique recovery

Over any extension of Fq, suppose marked words in PG(d,Fq) have every d+2 slots in frame position, and a candidate is a projective image of a word with at most t wrong reports, t>=1. After N=d+1+2t reports, if two distinct carriers remain, compare the honest slot sets of candidates from the two carriers. Any shared d+2 slots would contain a frame and identify the carrier. Inclusion-exclusion forces each honest set to have exactly N-t slots, their intersection to have d+1, and their error sets to be disjoint. Moreover each carrier contains reports in at most N-t slots: relative to any other candidate's honest set it can contain reports in at most d+1 of those slots, because those reports form a frame on every d+2. Thus *on a given viable carrier all models have exactly the same honest positions*, even if the raw report sequence had repetitions.

Consequently the number of viable carriers is at most floor(N/t), as their error sets are pairwise disjoint, and all errors are spent. The next read, at any fresh slot, determines the carrier: a match across distinct carriers would complete a common frame. If different classes on one carrier agree at no more than A slots after relabeling by a projectivity (without moving the marked positions), then any max(1,A+1-(N-t)) further fresh reads determine the class in this multiple-carrier branch.

For order 13 with two errors, N=6 and A=5. Thus at most three carriers remain at six; if there are several, *any* last two fresh slots suffice. The upper bound on A follows by normalizing every triple for each pair of inverse classes, with exact replay below. A projectivity between two given base words agreeing on at least three slots is already defined over the base field.

## Three carriers really occur, with three different classes

Let b^2=2 in F25. The common normalized reports at slots 0 through 5, in order, are
```
0, infinity, 1, 3+2b, T, (4+3b)T
```
where T is a root of 3b*T^2+4b*T+3 in the quadratic extension. The discriminant 2+4b is nonsquare in F25 (the replay checks this). The first orbit class fits slots 0,1,2,3; the second fits 0,1,4,5; the third fits 2,3,4,5. Their first two sublines are the base line and its T-multiple; they meet exactly at 0 and infinity. The third uses the last four reports and cannot be either first subline.

To verify compatibility, normalize each ordered triple to 0,1,infinity. For the first class normalize at (0,2,1), for the second at (0,4,1), and for the third at (2,4,3). The required fourth values are P=3+2b, Q=4+3b, R=4b. The first two equalities follow from the reports. The third is R=(QT-1)(T-P)/((QT-P)(T-1)), which expands to the stated irreducible quadratic. Thus the list of three is attained by actual marked orbit classes, not just arbitrary sublines.

## The opening with four coplanar reports already transfers

Use the same fixed opening 0,1,2,4 as the base eight-read decoder. If the first four reports lie on one F25-subline B, and at least three are distinct, B is determined by the reports. Follow the base decoder in that chart for the next two choices, substituting a base point for any off-B answer; preserve the original transcript separately. If the base decision tree stops early or sees an inadmissible branch, extend to six with unused slots, keeping any valid early output.

* If six reports leave multiple carriers, use the clean finish just proved.
* If they leave just B, the substituted transcript was valid within its two-error budget, so the base protocol finishes in eight.
* If they leave just a different carrier, it can agree with at most two of the initial four marked reports. Both errors are therefore spent and any two more fresh slots separate the remaining classes.
* If the first four reports had just two distinct points, both mistakes were already spent and the known clean quartet finishes directly.

Thus only openings of four distinct points on **no common F25-subline** still need a class-decoding argument. The three-carrier example above uses a different six-slot opening; it shows why assuming a unique carrier at six would not be a general transfer.

This is a marked geometric list bound. As in the archived [one-charge cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md), a common interface can force disjoint claims; the [one-owner compatibility test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md) warns that compatibility alone need not produce a common witness; [noisy parity syndrome repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/noisy-parity-column-defect-syndrome.md) is a separate example where the remaining uncertainty is much smaller than the original report space. Here disjointness concerns error *positions*, not factor degrees or Chebotarev splitting invariants.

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


const A=S.map(s=>norm(s[3],s[0],s[2],s[1]));
const B=S.map(s=>norm(s[5],s[0],s[4],s[1]));
const C=S.map(s=>norm(s[5],s[2],s[4],s[3]));
const sq=new Set(Array.from({length:25},(_,x)=>mul(x,x)));
const z=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++){
 let [P,Q,R]=[A[i],B[j],C[k]];
 let a=mul(sub(R,1),Q),b=sub(add(mul(Q,P),1),mul(R,add(Q,P))),c=mul(P,sub(R,1));
 let disc=sub(mul(b,b),mul(4,mul(a,c)));
 if(!sq.has(disc))z.push({i:i+1,j:j+1,k:k+1,P,Q,R,a,b,c,disc});
}

let max=0, witness=null;
for(let h=0;h<6;h++)for(let i=h+1;i<6;i++)
for(let a=0;a<13;a++)for(let b=a+1;b<13;b++)for(let c=b+1;c<13;c++){
 const J=[];for(let j=0;j<13;j++)if(norm(S[h][j],S[h][a],S[h][b],S[h][c])===norm(S[i][j],S[i][a],S[i][b],S[i][c]))J.push(j);
 if(J.length>max){max=J.length;witness=[h+1,i+1,J];}
}
if(max!==5 || A[0]!==13 || B[1]!==19 || C[2]!==20 || !z.some(o=>o.i===1&&o.j===2&&o.k===3&&o.disc===22)) throw Error('certificate');
console.log(max,witness);

```
