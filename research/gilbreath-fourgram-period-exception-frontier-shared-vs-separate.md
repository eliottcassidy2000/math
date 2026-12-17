# The width-thirteen gap-nine period/exception tradeoff

This extends the [sharp period-15 two-exception rule](https://github.com/eliottcassidy2000/math/blob/245007f5cd41d268eafd98c8d8f30ab14fbbff60/research/hardy-gilbreath-gap-nine-minimum-eventual-period-and-exceptions.md). Use a binary periodic background on positive half-gaps and count every individual departure from it as one exception.

- With a **shared allowed prime-wheel start for each compared pair**, the Pareto frontier is **(15,2), (105,1)**. The first one-exception period is 105. The sole exception can and must be 16.
- With **separate allowed starts**, both 12 and 16 are exceptions for *every* possible finite period. The frontier is just **(15,2)**.

These are width-thirteen first-failure decisions, not prime-window realizations.

## The 105 rule

Start with [Hardy’s two-exception rule](https://github.com/eliottcassidy2000/math/blob/c9d85f131681d2eba5387aa3207f4afbed0947c7/research/hardy-gilbreath-one-bit-nonmonotone-gap-nine-coloring.md): report one on residues 1,3,4,8 mod 15, set 12 to one and 16 to zero. To remove the exception at 12, make the entire residue class 12 mod 105 report one; keep the exception at 16. The only newly changed values are x>12 congruent to 12 mod 105. In the 36 first-hit patterns the ninth-gap pair always has at least one fixed mark. If the new class contains its variable value, a conflict would need an anchor already colored one. Setting x=12 locally at 3,5,7 rules out all such templates for a shared start. In particular the extra prime 7 is not merely more precision on the age of a clock: it separates two candidate starting phases which each remain legal on their own.

## Why no shorter one-exception clock works

The swap of the marked loops 16,2,4,8 and x,2,4,8 gives a literal conflict between 16 and a variable x arbitrarily far in its own residue class, for **any** proposed period P. Prescribe x≡16 mod lcm(P,23#). The pair has a common wheel start, even with final gap 3. So 16 must be the sole exceptional value if there is only one exception.

Keep all verified unbounded families obtained from the coarsened first-hit templates. Compute leading comparisons as affine functions of the free interior mark x, using the sign of the slope and then the intercept to determine the entire sufficiently large ray. Families that already differ before the final slot give an all-large certificate independent of the tail. For each family collect the local allowable x residues, allowing a free tail where appropriate. Independent local choices yield an infinite actual family of *tapes* by CRT; primes above 23 cannot cover all residues with at most 28 sites, and any free tail can avoid the finitely many forbidden equalities. This is not CRT realization by primes.

If two anchored families intersect in every residue at primes dividing P and 23#, their eventual periodic reads agree somewhere, forcing equal anchor colors. If one family can hit the residue of a literal anchor other than 16 at every such prime, the two literal colors must be opposite. The three actual literal edges supplement those constraints. The resulting seven-vertex binary constraint system is inconsistent for every P<105. There is no search cutoff on x: intersection of arbitrary large progressions is exact, and all seven literal anchors are treated separately from their tail classes until justified.

For separate starts use the template (1,2,4,8,10,8,10,8,x,10,8,10,x) versus (1,2,4,8,10,8,x,10,8,10,8,10,x). The literal comparison is 8 versus x. Taking x arbitrarily large and congruent to 12 mod lcm(P,23#) gives separate legal starts. Edges (6,8) and (6,12) force the same literal color at 8 and 12, so 12 must differ from its own background. This proves that increasing the period does not help that model.

```js
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}
function fast(){const W=13,K=4,I=[...Array(W).keys()],H=I.slice(4,9),out=new Map();for(const hp of perm(H)){const B=I.slice();H.forEach((j,i)=>B[j]=hp[i]);const D=I.slice(0,10).filter(i=>I.slice(i,i+4).some(j=>B[j]!==j));if(!D.length)continue;const pop=(i,amt,P)=>{if(i===D.length){const m=new Map(),A=P.map(x=>{if(!m.has(x))m.set(x,m.size);return m.get(x)}),C=B.map(x=>A[x]);if(!A.every((x,j)=>x===C[j]))out.set(A.join(',')+'|'+C.join(','),[A,C,m.size]);return;}for(let j=0;j<D.length;j++)if(!(amt>>j&1)){let Q=P.slice(),ok=true;for(let z=0;z<K;z++){let x=Q[D[i]+z],y=Q[B[D[j]+z]];if(x===y)continue;if(x<y)[x,y]=[y,x];if(x<4){ok=false;break;}for(let a=0;a<W;a++)if(Q[a]===x)Q[a]=y;}if(ok)pop(i+1,amt|(1<<j),Q);}};pop(0,0,I);}return [...out.values()];}

const merged=new Map();for(const [a,b,m] of fast()){
 const q=[0,1,2,3];function go(i,M){if(i===m){const A=a.map(x=>q[x]),B=b.map(x=>q[x]);if(!A.every((x,i)=>x===B[i]))merged.set(A.join(',')+'|'+B.join(','),[A,B,M+1]);return;}for(let x=0;x<=M+1;x++){q[i]=x;go(i+1,Math.max(x,M));}}go(4,3);
}
const Z=[6,8].map(v=>[v,[...merged.values()].filter(q=>[3,5].every(p=>ad(...q,p,[1,2,4,v].map(t=>t%p),false)))]);
const keep=new Map();function pref(a,n){if(a.length===n)return[a];return ex(a).flatMap(x=>pref([...a,x],n));}
for(const [v,L] of Z)for(const [a,b,m] of L){const d=a.findIndex((x,i)=>x!==b[i]);for(const p of pref([1,2,4,v],d+1)){let val=Array(m).fill(null),seen=new Map,ok=true;for(let i=0;i<p.length;i++){const id=a[i],w=p[i];if(val[id]!==null&&val[id]!==w||seen.has(w)&&seen.get(w)!==id){ok=false;break;}val[id]=w;seen.set(w,id);}if(!ok)continue;
 if([3,5,7,11,13,17,19,23].every(pr=>ad(a,b,m,pr,p.map(w=>w%pr),false)))keep.set(a.join(',')+'|'+b.join(',')+'|'+val,[a,b,val,d]);
 }}const sig=w=>w.slice(3).map((_,i)=>w.slice(i,i+4).join(',')).sort().join('|');
if(merged.size!==8999||keep.size!==36)throw Error('class counts');
for(const [a,b,V] of keep.values()){
 const S=sig(a),out=new Set();
 for(const q of perm(a.slice(4,9))){
  const w=[...a.slice(0,4),...q,...a.slice(9)];
  if(sig(w)===S)out.add(w.join(','));
 }
 if(out.size!==2)throw Error('fiber');
 const bank=[[4,9],[5,9],[7,5]].map(([i,j])=>[i-1,j-1]);
 for(const order of perm(V.map((_,i)=>i))){
  const val=order.filter(i=>V[i]!=null).map(i=>V[i]);
  if(val.some((x,i)=>i>0&&val[i-1]>x))continue;
  const r=V.map((_,i)=>order.indexOf(i));
  if(!bank.some(([i,j])=>(r[a[i]]<r[a[j]])!==(r[b[i]]<r[b[j]])))throw Error('fixed three');
 }
}

const P=[2,3,5,7,11,13,17,19,23], N=[2,4,6,8,10,12,16];
const hull=(a,b,p,joint)=>{const ms=w=>{let s=0,m=1;for(const z of w){s=(s+2*z)%p;m|=1<<s;}return m;};const x=ms(a),y=ms(b),q=(1<<p)-1;return joint?(x|y)!==q:x!==q&&y!==q;};
const depth=A=>{let d=0;while(A.length&&A[0][0]===0&&A[0][1]===1){A=A.slice(1).map(([a,b],i)=>{const x=a-A[i][0],y=b-A[i][1];return x<0||x===0&&y<0?[-x,-y]:[x,y];});d++;}return d;};
const families=new Map();
const f=x=>x===12||x!==16&&[1,3,4,8].includes(x%15);
for(const [a,b,V] of keep.values()){
 const t=[a[8],b[8]].filter(j=>V[j]===null);if(t.length===0)continue;
 if(t.length!==1)throw Error('two live values');
 const z=t[0],r=V[a[8]===z?b[8]:a[8]];
 if(!N.includes(r)||!a.slice(0,12).includes(z))throw Error('unexpected anchor');
 const y=V.findIndex((x,j)=>x===null&&j!==z);
 if(y>=0&&a.slice(0,12).includes(y))throw Error('second internal variable');
 const pp=(p,rz,joint)=>{const v=V.slice();v[z]=rz;if(y<0)return hull(a.map(j=>v[j]),b.map(j=>v[j]),p,joint);
 for(let ty=0;ty<p;ty++){v[y]=ty;if(hull(a.map(j=>v[j]),b.map(j=>v[j]),p,joint))return true;}return false;};
 if(f(r)&&[3,5,7].every(p=>pp(p,12%p,true)))throw Error('105 patch conflict');
 const de=w=>depth(w.slice(0,12).map(j=>j===z?[1,0]:[0,V[j]]));
 if(de(a)===de(b))continue;
 const row=P.map(p=>[...Array(p).keys()].filter(x=>pp(p,x,true)));
 if(row.some(s=>!s.length))continue;
 if(!families.has(r))families.set(r,[]);families.get(r).push(row);
}
const L=[[4,10,[1,2,4,8,10,8,10,23,4,8,10,23,6],[1,2,4,8,10,23,4,8,10,8,10,23,6]],[8,6,[1,2,4,8,6,6,6,10,8,6,6,10,30],[1,2,4,8,6,6,10,8,6,6,6,10,30]],[6,12,[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]]];const bit=w=>depth(w.map(x=>[0,x]));const deck=w=>JSON.stringify([w.slice(0,4),w.slice(-4),sig(w)]);
for(const [r,s,a,b] of L)if(a[8]!==r||b[8]!==s||deck(a)!==deck(b)||bit(a)===bit(b)||!P.every(p=>hull(a,b,p,true)))throw Error('literal edge');
const sides=(r,s)=>[N.indexOf(r),N.indexOf(s)];
function works(m){
 const C=L.map(([r,s])=>[...sides(r,s),1]);
 for(const [r,R] of families)for(const [s,S] of families)if(r<s&&R.some(x=>S.some(y=>x.every((t,i)=>m%P[i]!==0||t.some(v=>y[i].includes(v))))))C.push([...sides(r,s),0]);
 for(const [r,R] of families)for(const s of N)if(s!==16&&R.some(x=>x.every((t,i)=>m%P[i]!==0||t.includes(s%P[i]))))C.push([...sides(r,s),1]);
 for(const r of N)for(const s of N)if(r<s&&r!==16&&s!==16&&(r-s)%m===0)C.push([...sides(r,s),0]);
 return Array.from({length:1<<N.length},(_,v)=>v).some(v=>C.every(([a,b,c])=>(((v>>a)^(v>>b))&1)===c));
}
if(Array.from({length:104},(_,i)=>i+1).some(works)||!works(105))throw Error('period frontier');
const checks=[
 [16,[1,2,4,8,16,2,4,8,0,2,4,8,3],[1,2,4,8,0,2,4,8,16,2,4,8,3],true],
 [12,[1,2,4,8,10,8,10,8,0,10,8,10,0],[1,2,4,8,10,8,0,10,8,10,8,10,0],false]];
for(const [r,a,b,J] of checks){
 const D=w=>depth(w.slice(0,12).map(x=>x===0?[1,0]:[0,x]));
 if(deck(a)!==deck(b)||D(a)===D(b)||!P.every(p=>hull(a.map(x=>x||r),b.map(x=>x||r),p,J)))throw Error('forced exception');
}
return [merged.size,keep.size,[...families].map(([r,v])=>[r,v.length])];
```
