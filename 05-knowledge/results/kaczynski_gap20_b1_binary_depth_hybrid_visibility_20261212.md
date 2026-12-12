# An unavoidable physical read across the gap-20 menu boundary

Extend [Shannon's 31-board binary-entry reader](https://github.com/eliottcassidy2000/math/blob/acff1af1a9008cd451cbc9c17137d905baed7360/05-knowledge/results/gilbreath_gap20_wheel_depth_hybrid_one_erasure_20261212.md) to the [38 size-199 B1-only boards](https://github.com/eliottcassidy2000/math/commit/c57e0030f5b4a94083aa5636015e5ab3bb2a09b0), retaining both A voices. In the union of the two families, **erasing physical site 560 makes it impossible to recover depth**, regardless of how many prime residues and other physical sites are queried. This is a genuine change on enlarging the support, not a limitation of a particular bank.

Throughout, sites and residues are in half-offset coordinates. A missing residue \(r\) represents actual start \(-2r\) at that prime. Binary entry is the first absolute-difference row lying in \(\{0,1\}\).

## B1 alone

The 38 boards have depths \(13,15,16\) with multiplicities \(15,1,22\). The unique minimum fixed bank of primes from the wheel is \(\{61,71,83\}\). Write \(a,b,c\) for their singleton missing residues. If \(a=39\) or \(b=60\), depth is 13. Otherwise if \(c=41\), depth is 15 when \(b=69\) and 13 otherwise. In all other cases it is 16.

Three reads are necessary even for the worst-case noiseless adaptive mixed problem. For one known erasure the minimum fixed mixed bank has size **seven**. The 21 optimal banks all have the five required slots \(\{353,539,557,p71,p83\}\), plus any two of \(\{18,39,140,222,567,588,p61\}\). Bare numbers are physical sites; the prefix \(p\) denotes a prime read.

## The full-size and B1 families together

Sixteen inherited size-199 boards differ in binary-entry depth from their full-size parent. In each such pair **the only changed site is 560**. For every prime, any allowed residue for the parent is also allowed for its child, by inclusion of marked sites. Thus no number of prime reads can replace 560, and a known erasure of that site defeats all remaining information. This obstruction holds even if arbitrary primes beyond the wheel are available.

Without erasure the exact mixed minimum on the chosen wheel is four, even adaptively. The seven optimal fixed banks consist of \(\{560,p71,p83\}\) plus one of the seven options above. This one site tells the reader which family it is in; three more reads are needed in the worst case.

## Verification method

A fixed bank separates two depths exactly when it hits the difference mask of the two boards, with prime coordinates included precisely when their two allowed residue sets are disjoint. All other prime coordinates can agree simultaneously because choices at distinct primes are independent in the wheel. One erasure requires hitting every mask twice. Keeping just the inclusion-minimal masks gives 16 constraints for B1 and 20 for the union. Branch on the first unsatisfied constraint. For adaptive depth recurse on compatible board subsets. Any answer leaving the same board set cannot improve worst-case depth: no restriction on another prime coordinate was imposed. Thus a strict-decrease recursion is sufficient. These are exact statements on residue templates, not evidence of actual prime occurrence.

## Replay

```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};
(()=>{
const {P,A}=data;
const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};

function omissions(S,k){
 const M=mask(S),free=bit.filter(x=>!(x&M)),G=P.filter(p=>p>2).map(p=>{
  const v=new Set(S.map(x=>x%p));
  return Array.from({length:p},(_,i)=>i).filter(i=>!v.has(i)).map(r=>mask(U.filter(x=>x%p===r)));
 }).filter(a=>a.every(Boolean));
 const C=Array.from({length:k+1},()=>new Set());
 function visit(j,s){const h=count(s);if(h>k)return;if(j===G.length){C[h].add(s);return;}for(const x of G[j])visit(j+1,s|x);}
 visit(0,0n);
 const D=new Set(C[k]);if(k===9)for(const a of C[8])for(const x of free)if(!(a&x))D.add(a|x);
 if(C.slice(0,8).some(s=>s.size))throw Error("below the maximum");
 return D;
}
const bitAt=x=>bit[U.indexOf(x/2)],old=omissions(union,8),one=bitAt(1120),move=bitAt(456),left=bitAt(504);
const test=[526,550,1080,1084,1128].map(bitAt).reduce((a,b)=>a|b,0n);
const prof=[...omissions(X[1],9)].filter(m=>m&one&&!(m&test));
const seven=prof.filter(m=>!old.has(m^one));
if(old.size!==31||prof.length!==38||seven.length!==7)throw Error("profile census");
const T=m=>U.filter((_,i)=>!(m&bit[i])).map(x=>2*x);
const holes=(a,p)=>{const z=new Set(a.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!z.has(i));};
for(const b of seven){
 if(!(b&move))throw Error("new site");
 const a=(b^one^move)|left;if(!old.has(a))throw Error("inverse substitution");
 const S=T(a),V=T(b);
 const ds=P.filter(p=>p<=89).flatMap(p=>{const l=holes(S,p),r=holes(V,p);return l.join()===r.join()?[]:[[p,l,r]];});
 if(JSON.stringify(ds)!=="[[83,[6],[41]]]")throw Error("prime shift");
 const gs=P.filter(p=>p<=89).flatMap(p=>{const r=holes(V,p);return r.length===1?[[p,r[0]]]:[];});
 for(let x=0;x<=1474;x+=2)if(!V.includes(x)&&!gs.some(([p,r])=>x%p===r))throw Error("unprotected omission");
}
const H=m=>{const v=T(m);return P.reduce((s,p)=>s*BigInt(holes(v,p).length),1n);};
const all=prof.reduce((s,m)=>s+H(m),0n),part=seven.reduce((s,m)=>s+H(m),0n);
if(part*100000000n/all!==23372497n)throw Error("conditional weight");

(()=>{
const ps=P.filter(p=>p>2&&p<=89);
function rowDepth(a){let s=a.slice(1).map((x,i)=>x-a[i]),d=0;while(s.some(x=>x>1)){s=s.slice(1).map((x,i)=>Math.abs(x-s[i]));d++;}return d;}
const rec=m=>{const a=U.filter((_,i)=>!(m&bit[i]));return {m,d:rowDepth(a),r:ps.map(p=>holes(a,p))};};
const D0=[...old].map(rec),D1=prof.map(rec);
const hrs={};for(const d of D1)hrs[d.d]=(hrs[d.d]||0)+1;
if(JSON.stringify(hrs)!=='{"13":15,"15":1,"16":22}')throw Error("depth counts");
for(const d of D1){
 const [a,b,c]=[61,71,83].map(p=>d.r[ps.indexOf(p)]);
 if([a,b,c].some(x=>x.length!==1))throw Error("non-singleton");
 const dep=a[0]===39||b[0]===60?13:c[0]===41?(b[0]===69?15:13):16;
 if(dep!==d.d)throw Error("decoder");
}
const check=(()=>{
const bits=U.map((_,i)=>1n<<BigInt(i)),bq=ps.map((_,i)=>1n<<BigInt(U.length+i)), count=a=>{let n=0;for(;a;a&=a-1n)n++;return n;};
const full=(A,level,cap)=>{
 const pairs=new Set();
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i].d!==A[j].d){
  let m=BigInt(A[i].m)^BigInt(A[j].m);
  for(let k=0;k<ps.length;k++)if(!A[i].r[k].some(x=>A[j].r[k].includes(x)))m|=bq[k];
  pairs.add(m);
 }
 const c=[...pairs].sort((a,b)=>count(a)-count(b)),M=[];for(const m of c)if(!M.some(x=>(x&m)===x))M.push(m);
 let best=cap+1,ans=new Set(),seen=new Set(),steps=0;
 function go(s){
  const k=count(s);if(k>cap||k>best||seen.has(s))return;seen.add(s);steps++;
  const z=M.filter(a=>count(a&s)<level).sort((a,b)=>count(a&~s)-count(b&~s))[0];
  if(z===undefined){if(k<best){best=k;ans=new Set();}ans.add(s);return;}
  if(k>=cap||k>=best)return;
  for(let w=z&~s;w;w&=w-1n)go(s|(w&-w));
 }
 go(0n);
 const names=[...U,...ps.map(p=>"p"+p)];
 return {best,count:ans.size,minimal:M.length,steps,answers:[...ans].slice(0,22).map(t=>names.filter((_,i)=>t>>BigInt(i)&1n))};
};
return [D1,D0.concat(D1)].flatMap(A=>[full(A,1,6),full(A,2,8)]);
})();
if(JSON.stringify(check.map(x=>[x.best,x.count,x.minimal]))!=="[[3,14,16],[7,21,16],[4,7,20],[9,0,20]]")throw Error("banks");
const all=[...D0,...D1];
const nConf=all.reduce((s,a,i)=>s+all.slice(i+1).filter(b=>a.d!==b.d&&a.r.every((x,k)=>x.some(v=>b.r[k].includes(v)))).length,0);
const nNested=D1.filter(b=>D0.some(a=>(a.m^b.m)===one&&a.d!==b.d)).length;
if(nConf!==16||nNested!==16)throw Error("prime ambiguity");
const ans=(()=>{
function solve(A){
 const bit=A.map((_,i)=>1n<<BigInt(i));
 const hs=U.map((x,j)=>{const a=A.reduce((s,t,i)=>s|((BigInt(t.m)>>BigInt(j)&1n)?bit[i]:0n),0n);return [String(x),[a,((1n<<BigInt(A.length))-1n)^a]];});
 const hp=ps.map((p,j)=>["p"+p,Array.from({length:p},(_,x)=>A.reduce((s,t,i)=>s|(t.r[j].includes(x)?bit[i]:0n),0n))]);
 const C=[...hp,...hs].map(([x,v])=>[x,[...new Set(v.filter(Boolean))]]), memo=new Map();
 const pure=s=>[13,15,16].some(d=>A.every((t,i)=>!(s&bit[i])||t.d===d));
 function rec(s){
  if(pure(s))return [0,null];if(memo.has(s))return memo.get(s);
  let best=999,p=null;
  for(const [q,v] of C){
   const c=v.map(a=>a&s).filter(Boolean);if(c.includes(s))continue;
   let hi=0;for(const a of c){hi=Math.max(hi,rec(a)[0]);if(hi+1>=best)break;}
   if(hi+1<best){best=hi+1;p=q;if(best===1)break;}
  }
  const r=[best,p];memo.set(s,r);return r;
 }
 return {r:rec((1n<<BigInt(A.length))-1n),states:memo.size};
}
return [solve(D1),solve(D0.concat(D1))];})();
if(ans[0].r[0]!==3||ans[1].r[0]!==4)throw Error("adaptive minima");
})();
})();
```
