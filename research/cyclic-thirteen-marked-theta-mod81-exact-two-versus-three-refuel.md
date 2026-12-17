# The two marked thirteen-clock extensions have different fourth-digit costs

[Euler and Erdős found exactly two minimal mod-27 continuations of the marked mod-9 theta](https://github.com/eliottcassidy2000/math/blob/e779274e4d8e4e5d2fdfc0b24214aff145d207b5/research/cyclic-thirteen-marked-theta-exact-four-edge-refuel-mod27.md). Keep the **actual mod-27 coefficients** of each and allow all fourteen old positions to be reused at the next digit. The first continuation takes **exactly two** new positions mod 81, with a unique minimal extension; the second takes **exactly three**, with three minimal extensions. The old-position columns have rank fourteen in both cases. This is a statement about **retaining each of the two named charts**, not a lower bound on a fresh mod-81 start. In fact [an unrelated fixed 15-edge table works at every ternary precision](https://github.com/eliottcassidy2000/math/blob/23b8c7ba1fffe1ee5a7f21eac90cc8520e98e968/research/cyclic-thirteen-all-digit-score-preserving-star-rank-repair.md), so minimizing the earlier digit does not minimize the cost of continuing it.

The first extra positions are (0,11),(1,9), with multipliers +1,−1 of 27. For the second, one minimal triple is (0,1),(0,12),(1,3), with multipliers +1,−1,−1. The code below produces the complete corresponding edits, including reusing old positions.

## Exact next-digit check

Use the leading six-vertex unit principal block, and form its Schur complement modulo the desired precision. At a valid input modulus M the new target is minus the old Schur residual divided by M, reduced mod 3. That target is linear in the next correction E: the derivative of the Schur complement is the bracket of E on the lifted kernel, whose first-digit values are the seven normalized free columns already used at mod 9. One way to see it is to differentiate the identity expressing the Schur complement by applying the two free-column frames to the original form: derivatives of either frame pair to zero because each derivative has pivot support and the opposite frame pairs to zero with pivot rows. The derivative reduces to the first-digit frame since M is already a multiple of 3. Add the row-sum residual divided by M to the same target and take the quotient by old columns.

For each marked continuation modulo 27, enumerate signed new columns in that quotient. For the first, exactly one pair hits and no single hits; for the second no pair hits and exactly three triples hit. These are counts of physical supports because the positive/negative coefficients at the hitting supports are unique. All corrections preserve the scores mod 81. To make the scores zero over Z, view the final correction as a circulation mod 81: its integer divergence is a multiple of 81, with total zero on each component of the marked graph. Route its negative along a spanning forest of that same graph. This keeps the support and every fourth digit. Thus the modular and exact-score continuation budgets coincide.

## Replay

```js
function run(){
const n=13,m=(x,p)=>(x%p+p)%p;
const signs=new Set([1,3,7,8,9,11]);
const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j===i?0:signs.has(m(j-i,n))?1:-1));
const old=A.map(row=>row.slice()),match=[["1,11","2,5","4,11","5,10"],["3,7","3,10","4,7","9,10"]];
for(const [L,h] of [[[0,9],6],[[0,4,1,6,12,9],-3],[[0,10,2,11,9],-3]])for(let k=1;k<L.length;k++){const i=L[k-1],j=L[k];old[i][j]+=h;old[j][i]-=h;}
function sch(B,p){
const R=Array.from({length:6},(_,i)=>Array.from({length:13},(_,j)=>m(j<6?B[i][j]:-B[i][j],p)));
for(let c=0;c<6;c++){const t=R.findIndex((v,i)=>i>=c&&v[c]%3);[R[c],R[t]]=[R[t],R[c]];let inv=1;while(m(inv*R[c][c],p)!==1)inv++;R[c]=R[c].map(x=>m(x*inv,p));for(let i=0;i<6;i++)if(i!==c){const a=R[i][c];R[i]=R[i].map((x,j)=>m(x-a*R[c][j],p));}}
const F=Array.from({length:7},(_,i)=>i+6);
return F.flatMap((i,k)=>F.slice(k+1).map(j=>m(B[i][j]+R.reduce((z,row,u)=>z+B[i][u]*row[j],0),p)));
}
const K=Array.from({length:7},(_,j)=>Array.from({length:13},(_,i)=>i===j+6?1:0));
{
const R=Array.from({length:6},(_,i)=>A[i].map(x=>m(x,3)));
for(let c=0;c<6;c++){
 const t=R.findIndex((v,i)=>i>=c&&v[c]);[R[c],R[t]]=[R[t],R[c]];
 R[c]=R[c].map(x=>m(x*R[c][c],3));
 for(let i=0;i<6;i++)if(i!==c){const a=R[i][c];R[i]=R[i].map((x,j)=>m(x-a*R[c][j],3));}
}
for(let j=0;j<7;j++)for(let i=0;i<6;i++)K[j][i]=m(-R[i][j+6],3);
}
const C=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)C.push({i,j,col:Array.from({length:n},(_,r)=>+(i===r)-+(j===r)).concat(K.flatMap((u,a)=>K.slice(a+1).map(v=>m(u[i]*v[j]-u[j]*v[i],3))))});
const oe=new Set("0,9 0,4 1,4 1,6 6,12 9,12 0,10 2,10 2,11 9,11".split(" "));
function lift(B,M,L){
 const er=B.map(w=>w.reduce((z,x)=>z+x)).concat(sch(B,3*M));
 if(er.some(x=>x%M))throw Error("prior precision");
 const T=er.map(x=>m(-x/M,3)),basis=[];
 const red=(v,w)=>{v=v.map(x=>m(x,3));for(const b of basis){const x=v[b.k];if(x){for(let i=b.k;i<v.length;i++)v[i]=m(v[i]-x*b.v[i],3);if(w)for(let i=0;i<w.length;i++)w[i]=m(w[i]-x*b.w[i],3);}}return v;};
 L.forEach((x,i)=>{const w=L.map((_,j)=>+(i===j)),v=red(x.col,w),k=v.findIndex(Boolean);if(k>=0){const t=v[k];basis.push({k,v:v.map(x=>m(t*x,3)),w:w.map(x=>m(t*x,3))});basis.sort((a,b)=>a.k-b.k);}});
 const rest=C.filter(x=>!L.includes(x));const choose=(extra)=>{
  const t=T.slice();for(const [i,c] of extra)for(let j=0;j<t.length;j++)t[j]=m(t[j]-c*rest[i].col[j],3);
  const w=L.map(()=>0);if(red(t,w).some(Boolean))return null;
  const R=B.map(v=>v.slice()),ed=[];
  function edit({i,j},c){let u=c===2?-1:c;R[i][j]+=M*u;R[j][i]-=M*u;if(c)ed.push([i,j,u]);}
  L.forEach((a,k)=>edit(a,m(-w[k],3)));for(const [i,c]of extra)edit(rest[i],c);
  return {R,ed};
 };
 const idx=Array.from({length:T.length},(_,i)=>i).filter(i=>!basis.some(x=>x.k===i));
 const bits=v=>idx.reduce(([a,b],j,i)=>[a|((v[j]===1?1:0)<<i),b|((v[j]===2?1:0)<<i)],[0,0]);
 const tl=bits(red(T)),pt=rest.map(x=>bits(red(x.col))),fac=(z,t)=>t===1?z:[z[1],z[0]];
 return {choose,idx,tl,pt,rest,rank:basis.length};
}
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];const hash=z=>z.join(),neg=z=>[z[1],z[0]],mul=(z,c)=>c===1?z:neg(z);
const out=[];
for(const S of match){
 const L=C.filter(({i,j})=>oe.has([i,j].join())||S.includes([i,j].join()));const A27=lift(old,9,L).choose([]);if(!A27)throw Error("mod27 witness");
 const F=lift(A27.R,27,L),pt=F.pt;let best=5,collect=[];
 const K=new Map(),P=new Map();
 function take(ls){const r=F.choose(ls);if(!r)throw Error("code mismatch");if(ls.length<best){best=ls.length;collect=[];}if(ls.length===best)collect.push({extra:ls.map(([i,x])=>[F.rest[i].i,F.rest[i].j,x]),ed:r.ed,B:r.R,ed27:A27.ed});}
 if(F.tl.every(x=>!x))take([]);
 for(let i=0;i<pt.length;i++)for(let x=1;x<=2;x++){const k=hash(mul(pt[i],x));if(!K.has(k))K.set(k,[]);K.get(k).push([i,x]);}
 for(const v of K.get(hash(F.tl))??[])take([v]);
 if(best>=2)for(let i=0;i<pt.length;i++)for(let j=i+1;j<pt.length;j++)for(let a=1;a<=2;a++)for(let b=1;b<=2;b++){
   const u=add(...mul(pt[i],a),...mul(pt[j],b)),k=hash(u);if(!P.has(k))P.set(k,[]);P.get(k).push({u,ij:[[i,a],[j,b]]});
   if(k===hash(F.tl))take([[i,a],[j,b]]);
 }
 if(best>=3)for(const arr of P.values())for(const x of arr)for(const v of K.get(hash(add(...F.tl,...neg(x.u))))??[])if(x.ij[1][0]<v[0])take([...x.ij,v]);
 if(best>=4)for(const arr of P.values())for(const x of arr)for(const y of P.get(hash(add(...F.tl,...neg(x.u))))??[])if(x.ij[1][0]<y.ij[0][0])take([...x.ij,...y.ij]);
 out.push({S,best,count:collect.length,first:collect[0],rank:F.rank});
}
return out;
}
const result=run();
if(result.map(x=>[x.best,x.count,x.rank].join()).join("|")!=="2,1,14|3,3,14")throw Error("boundary census");
for(const x of result){
 if(x.first.B.some(row=>row.reduce((a,b)=>a+b)%81))throw Error("score");
}

```

Archive draws: [prefix Smith observability](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86), [the skew-Sylvester tournament resolvent tower](https://github.com/eliottcassidy2000/math/commit/afa91816f381c861d43dabfa1f514aa03cc3264b), and [Petersen versus triangle read budgets](https://github.com/eliottcassidy2000/math/commit/6ff6b14caed36f5aab2ad1f581892c807253ffb1). The common move is separating the current available read span from the first genuinely new defect.
