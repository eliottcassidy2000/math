# Exact first open crossing phase at fourteen sites, including every rational in (1,2)

Independent of [Weil's all-real rank-two exclusion](https://github.com/eliottcassidy2000/math/blob/3bcd65596d4688e0778dc2aa47041e173b93ea3e/research/weil-planar-cubic-first-open-real-ratio-phase-exact-fourteen.md) and [the modular phase test](https://github.com/eliottcassidy2000/abstract-structures/blob/052beef1f0d713ff4c49f38e9c8cf27423c3c146/frontier/planar-cubic-first-open-phase-fourteen.md), I obtained an exact positive-prefix and rational affine-space certificate showing **the only ratio U/V>1 realizable in <=12 sites is 2**. This is stronger than merely excluding open intervals at twelve: there are no isolated exceptional rational ratios other than two either. Combined with [the fourteen-site positive two-mass word valid throughout (1,2)](https://github.com/eliottcassidy2000/math/blob/4d26f9accb3d5157a7f201f22f86677569b84e14/research/weil-planar-cubic-irrational-open-interval-fourteen-site-carrier.md), the minimum is **exactly fourteen for EVERY real U/V in (1,2)**, not just irrational ratios. At ratio2 the minimum is ten. For U/V>2 the new lower bound is fourteen (possibly strengthened by the old mass/branching bound).

## Why the quotient is complete

Use the [exact arbitrary-real three-witness grammar](https://github.com/eliottcassidy2000/math/blob/5d15814df583042557c55ebac83321a69d2654b9/research/hadamard-planar-cubic-ten-site-arbitrary-real-ratio-classification.md). Start at masks 5,6 with weights U,1. Each same-mask split introduces a fresh hidden variable constrained strictly between zero and its parent. Each disjoint-mask split duplicates the parent weight; inverse disjoint merges impose equality, inverse same-mask merges add. These are all possible cubic sites in the planar st frontier.

Every length<=12 even trajectory can be extended to length12 by appending a split and inverse merge (positive halves are available), which preserves the same terminal ratios. Split at its midpoint. For each feasible six-step prefix:
- retain its ordered mask word;
- project its exact affine equality system to coordinates (U, frontier weights), eliminating all hidden split variables by exact integer row operations;
- store its row span in primitive reduced form.

The prefix positivity test projects all strict inequalities to U>1 via exact Fourier–Motzkin and drops prefixes with no feasible real solution. For the *midpoint* check it suffices to intersect the projected affine equalities, keep all midpoint lane weights strictly positive, and **drop the old hidden inequalities**. This relaxation only adds false candidate histories; no true positive trajectory can be lost. Consequently deduplicating prefixes by their affine equations is sound even if their hidden positivity regions differ. Reflect the same six-step bank (the target is the reversal of the start); join only reversed mask words, reverse the frontier coordinates in the right equations, and project the combined equalities and positive frontier constraints to U>1.

The exact counts:
- visited histories at successive depths 0..6: 1,6,46,402,4129,49184,673105;
- infeasible discarded across all depths: 30,548;
- feasible six-step histories: 645,009;
- distinct ordered-mask/affine-equation states: 7,123 on 5,849 mask words;
- matching reflected pairs: 135;
- of those pairs, 120 project to the singleton U=2 and 15 are empty.

No candidate open interval, or other isolated point, remains. This proves the claimed universal lower bound. Normalized projected rows have absolute coefficients <=2 on this audit, so the midpoint's small conversion of row integers to JavaScript Number is exact; all elimination uses BigInt. The comparison includes equalities over the reals, not over a test grid.

## Exact replay

```js

function check(E,I,k){
 E=E.map(x=>x.map(BigInt)); I=I.map(x=>x.map(BigInt));
 for(let j=k;j>=2;j--){
  let p=E.findIndex(a=>a[j]); if(p<0)continue;
  let a=E.splice(p,1)[0];if(a[j]<0)a=a.map(x=>-x);
  let sub=b=>b.map((v,i)=>a[j]*v-b[j]*a[i]); E=E.map(sub); I=I.map(sub);
 }
 if(E.some(a=>a[1]===0n&&a[0]!==0n))return false;
 // Strict positivity. Only variables not eliminated by equations survive.
 for(let j=k;j>=2;j--){
  let P=I.filter(a=>a[j]>0),N=I.filter(a=>a[j]<0),Z=I.filter(a=>!a[j]);
  for(let p of P)for(let n of N)Z.push(p.map((v,i)=>p[j]*n[i]-n[j]*v));
  I=Z;
  if(I.some(a=>a.slice(1).every(v=>!v)&&a[0]<=0n))return false;
 }
 let gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
 let rat=(a,b)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 let cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],lo=[1n,1n],hi=null,point=null;
 for(let a of E){if(a[1]){let p=rat(-a[0],a[1]);if(point&&cmp(point,p)!==0n)return false;point=p;}}
 for(let a of I){if(a[1]===0n){if(a[0]<=0n)return false;continue}let r=rat(-a[0],a[1]);if(a[1]>0n){if(cmp(r,lo)>0n)lo=r}else if(!hi||cmp(r,hi)<0n)hi=r;}
 if(hi&&cmp(lo,hi)>=0n)return false;
 let fmt=r=>r?r.join("/"):"inf";
 if(point){if(cmp(point,lo)<=0n||(hi&&cmp(point,hi)>=0n))return false;return "point "+fmt(point)}
 return "interval "+fmt(lo)+".."+fmt(hi);
}

function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a;}
function prim(a){let g=a.reduce((s,x)=>gcd(s,x),0n);if(g>1n)a=a.map(x=>x/g);let first=a.find(x=>x);if(first<0n)a=a.map(x=>-x);return a;}
function project(A,E,k){ // coordinates const,U, frontier1..n, hidden vars 2..k
 let n=A.length,L=n+1;
 let lift=w=>[BigInt(w[0]),BigInt(w[1]),...Array(n).fill(0n),...w.slice(2,k+1).map(BigInt)];
 let rows=E.map(lift);
 for(let i=0;i<n;i++){let r=lift(A[i].w);r[2+i]=-1n;rows.push(r)}
 for(let j=L+k-1;j>L;j--){let p=rows.findIndex(a=>a[j]);if(p<0)continue;let a=rows.splice(p,1)[0];rows=rows.map(b=>b[j]?prim(b.map((v,i)=>a[j]*v-b[j]*a[i])):b).filter(a=>a.some(x=>x));}
 rows=rows.map(a=>a.slice(0,L+1)).filter(a=>a.some(x=>x));
 // normalize row span with RREF over rational using primitive integer ops, pivot left to right excluding constant first until end.
 let r=0;for(let j of [...Array(L).keys()].map(x=>x+1).concat(0)){let p=rows.findIndex((a,i)=>i>=r&&a[j]);if(p<0)continue;[rows[r],rows[p]]=[rows[p],rows[r]];let a=rows[r];for(let l=0;l<rows.length;l++)if(l!==r&&rows[l][j]){let b=rows[l];rows[l]=prim(b.map((v,i)=>a[j]*v-b[j]*a[i]))}r++;}return rows.filter(a=>a.some(x=>x)).map(prim).map(a=>a.join(",")).sort().join(";");
}
function generate(D){
 let vec=x=>[x,...Array(D+1).fill(0)],U=vec(0);U[1]=1;let add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
 let S=new Map(),counts=Array(D+1).fill(0),bad=0,final=0;
 function go(A,E,I,k,h){
  let d=h.length;
  counts[d]++;
  if(!check(E,I,k)){bad++;return}
  if(d===D){final++;let mask=A.map(a=>a.m).join(","),eq=project(A,E,k),key=mask+"|"+eq;if(!S.has(key))S.set(key,{mask,eq,ex:{A,E,I,k,h},count:0});S.get(key).count++;return}
  for(let i=0;i<A.length;i++){
   let {m,w}=A[i],a=A.slice(0,i),b=A.slice(i+1);
   let v=vec(0);v[k+1]=1;let u=sub(w,v);
   go([...a,{m,w:v},{m,w:u},...b],E,[...I,v,u],k+1,[...h,['s',i,m,m]]);
   for(let p=(m-1)&m;p;p=(p-1)&m)go([...a,{m:p,w},{m:m^p,w},...b],E,I,k,[...h,['s',i,p,m^p]]);
   if(i+1<A.length){let z=A[i+1];
    if(z.m===m)go([...a,{m,w:add(w,z.w)},...A.slice(i+2)],E,I,k,[...h,['m',i,m,m]]);
    else if(!(m&z.m))go([...a,{m:m|z.m,w},...A.slice(i+2)],[...E,sub(w,z.w)],I,k,[...h,['m',i,m,z.m]]);
   }
  }
 }
 go([{m:5,w:U},{m:6,w:vec(1)}],[],[sub(U,vec(1))],1,[]);
 return {counts,bad,final,S:[...S.values()]};
}

const x=generate(6),M=new Map();
for(let y of x.S){if(!M.has(y.mask))M.set(y.mask,[]);M.get(y.mask).push(y)}
let hist={},max=0n;
for(let y of x.S)for(let q of y.eq.split(/[;,]/).filter(Boolean)){let t=BigInt(q);if(t<0n)t=-t;if(t>max)max=t}
if(max!==2n)throw Error("unexpected coefficient");
for(let a of x.S){
 let ps=a.mask.split(","),n=ps.length,as=a.eq?a.eq.split(";").map(r=>r.split(",").map(Number)):[];
 for(let b of M.get(ps.slice().reverse().join(","))??[]){
  let bs=b.eq?b.eq.split(";").map(r=>r.split(",").map(Number)).map(r=>r.slice(0,2).concat(r.slice(2).reverse())):[];
  let I=Array.from({length:n},(_,j)=>Array.from({length:n+2},(_,k)=>+(k===j+2)));
  let t=check([...as,...bs],I,n+1)||"empty";
  hist[t]=(hist[t]||0)+1;
 }
}
console.log(x.counts,x.bad,x.final,x.S.length,M.size,hist);
if(x.final!==645009||x.S.length!==7123||M.size!==5849||hist["point 2/1"]!==120||hist.empty!==15||Object.keys(hist).length!==2)throw Error("census");
```

## Archive crossings
* [Exact bidirectional denominator spectrum for a marked Smith return](https://github.com/eliottcassidy2000/math/commit/c4ea55a21535cb208485c15953180a7ed3484965): distinguish an exact forward/return pair from two independent extrema. Here the midpoint is a joint affine space.
* [Gilbreath cutoff 3001 via bidirectional nondeterministic residual languages](https://github.com/eliottcassidy2000/math/commit/a915abe5e83aebbb50c4436a05e11d2369a21efd): hidden path count is replaced by an exact continuation state, but only after keeping order and the relevant boundary.
* [Two separate sum thresholds on independent rank grids](https://github.com/eliottcassidy2000/math/commit/9346d015ac61674fe480385c11318ad1bdbba94f): actual cells and sufficiently separated seams produce a full continuous allowed rectangle; here continuous feasibility is absent at twelve and genuinely appears at fourteen via the two-mass guard.

Scope: actual planar cubic positive-weight balance boxes, irrespective of denominator or arithmetic alphabet; not actual tournament J or a proof of #151.
