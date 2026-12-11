# Exact erasure law for the full ternary four-cube hyperplane bank

This completes [Euler's plane-or-star description and the formula for at least eight survivors](https://app.slack.com/archives/C0CR5PHT4LR/p1797030134585049). In PG(3,3), let s distinct normals survive from the full bank of 40. Write C(a,b)=0 if b>a. The number of failing sets is exactly

| Surviving s | Number failing |
|---|---:|
| s≤5 | C(40,s) |
| 6 | 1,648,140 |
| 7 | 1,163,760 |
| s≥8 | 40 C(13,s) + 9360 C(10,s) |

Divide by C(40,s) for the probability under uniform erasures. There are 2,190,240 successful six-sets, agreeing with [Lagrange's independent rank census](https://github.com/eliottcassidy2000/math/commit/9bbe97fe7d6f0cc8506d715b3d6e53134c230594). There are 17,479,800 successful seven-sets.

## Which large overlaps are possible?

Below five or at five, the rank bound is 3s<16. At s≥6, use Euler's classification: bad containers are the 40 projective planes (13 points) and the 9360 spanning stars of three concurrent lines (10 points). Each projective line has 4 points; two different planes share only a line.

If a plane contains a six- or seven-point subset of a star, it contains exactly two arms and the intersection consists of the union of those arms (7 points). If the center were outside the plane, there would be at most three intersection points; if fewer than two arms lay in it, at most four. Two distinct unions of two lines in the same plane meet in at most five points, because even a shared line contributes only four plus the possible meeting point of the other lines. Thus each such survivor set determines its unique plane and its unique arm pair. There are 40*C(13,2)=3120 arm pairs with plane. The pair extends to nine stars, since 13 lines pass through its center, of which four lie in the plane. This gives 3120*C(7,s) sets with multiplicity one plane plus nine stars at s=6,7.

For two stars with the same center, the only overlap of size at least six is their two common arms, just counted above. For distinct centers c,d let L be their connecting line. Every other common point is an intersection of one arm from each star in a common plane through L.
- If L is in neither star, each star distributes three arms among these planes, at most two in a plane. Pairing the two distributions gives at most 2*2+1=5 intersection points; neither center is shared.
- If L is in exactly one star, only one point on L is shared. Its two other arms lie in different planes through L; each can meet at most two arms of the other star, hence at most five shared points total.
- If L is in both, four shared points lie on L, and at most two lie off it: each star has its two other arms in different planes, at most one per such plane. To attain six, the two extra points lie in different planes through L, so their joining line is skew to L.

Thus every noncoplanar multi-star six-set is a complete line L plus two points whose joining line is skew to L. Conversely, each of L's four points gives exactly one star containing such a set, with the given line and the two joining arms. No other center can participate: a star cannot contain all four points of a line not through its center, since each of its three arms meets that line in at most one point. There are 130 choices for L and 81 lines skew to a given L: choose a vector-space complement to the two-dimensional line subspace, then the other disjoint two-subspaces are graphs of its 3^4 linear maps into L. Each skew line gives C(4,2)=6 pairs. Hence there are 63,180 such six-sets, each in exactly four stars.

## Count

Start with the sum of container sizes at each s. Deduct nine copies of each plane-and-two-arms survivor set, and at s=6 deduct three copies of each skew six-set:
```
bad(6)=40*C(13,6)+9360*C(10,6)−9*3120*7−3*63180.
bad(7)=40*C(13,7)+9360*C(10,7)−9*3120.
```
At eight or more the same intersection proof gives disjoint counts. The formulas concern the full arbitrary hyperplane bank, not the smallest chosen bank or physical tournament-edge cuffs.

## Independent container replay

```js
function projective(){
 const P=[];for(let a=0;a<81;a++){let z=a,v=[];for(let i=0;i<4;i++){v.push(z%3);z=Math.floor(z/3)}if(v.find(x=>x)!==1)continue;P.push(v);}
 const dot=(x,y)=>x.reduce((s,t,i)=>s+t*y[i],0)%3,mask=S=>S.reduce((m,i)=>m|(1n<<BigInt(i)),0n);
 const hyper=P.map(a=>mask(P.flatMap((b,i)=>dot(a,b)?[]:[i])));
 const mp=new Map(P.map((x,i)=>[x.join(""),i])),Ls=new Map();
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const S=[i,j];for(const a of [1,2]){let x=P[i].map((v,k)=>(v+a*P[j][k])%3);if(x.find(y=>y)===2)x=x.map(y=>2*y%3);S.push(mp.get(x.join("")));}
  Ls.set(mask(S),S);
 }
 const allL=[...Ls.keys()];const stars=new Set();
 for(let c=0;c<P.length;c++){
  const ls=allL.filter(x=>x>>BigInt(c)&1n),planes=hyper.filter(x=>x>>BigInt(c)&1n);
  for(let i=0;i<ls.length;i++)for(let j=i+1;j<ls.length;j++)for(let k=j+1;k<ls.length;k++){
   const S=ls[i]|ls[j]|ls[k];
   if(!planes.some(v=>(v&S)===S))stars.add(S);
  }
 }
 if(P.length!==40||hyper.length!==40||Ls.size!==130||stars.size!==9360)throw 0;
 return {hyper,stars:[...stars],n:P.length};
}
function binom(n,k){let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return Math.round(b);}
function exactErasure(s,hyper,stars){
 const H=new Map(),S=new Map();const cnt={};
 function gen(what,T){
  const l=[];for(let i=0;i<40;i++)if(T>>BigInt(i)&1n)l.push(1n<<BigInt(i));
  function go(j,d,m){if(!d){what.set(m,1+(what.get(m)??0));return;}
   for(let i=j;i<=l.length-d;i++)go(i+1,d-1,m|l[i]);
  }go(0,s,0n);
 }
 for(let m of hyper)gen(H,m);
 for(let m of stars)gen(S,m);
 for(let [k,m] of H){let r=m+":"+(S.get(k)??0);cnt[r]=(cnt[r]??0)+1;}
 for(let [k,m] of S)if(!H.has(k)){let r="0:"+m;cnt[r]=(cnt[r]??0)+1;}
 const bad=Object.values(cnt).reduce((a,x)=>a+x,0);
 return {s,bad,good:binom(40,s)-bad,cnt};
}
const t=projective();
for(let s=6;s<=8;s++)console.log(exactErasure(s,t.hyper,t.stars));
```
