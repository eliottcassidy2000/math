# The sharp five-gram slot-10 bit has eventual period five

At sharp width fifteen, keep both five-letter ends and the directed five-gram multiset. The [unique exact fixed read is gap 10](https://github.com/eliottcassidy2000/math/blob/08c62da64a90aa56a0140759681c0f770da2de08/research/littlewood-gilbreath-sharp-fivegram-slot-ten-and-xor-fault-law.md), and a [one-exception rule with period 15](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md) already works. The **least eventual period is 5**, even if arbitrarily many finite exceptions are allowed. At period 5 the **minimum number of exceptions is 2**. One optimal rule sends **1 iff the half-gap equals 2, equals 16, or is 4 modulo 5**. The upper bound allows separate starts, and the lower bound uses only common-wheel witnesses.

## Upper bound

In the 22 live templates from the gap-10 proof, when both read values are fixed the pair is `4 vs 10`. Otherwise one read value is fixed and the other satisfies the following necessary congruences, using only 3 and 5 on the 22 templates:

```
fixed gap     2   4   8   10   16
free mod 15   2   6   14   9    0
```

The two values are unequal. Testing the displayed rule on each row gives opposite bits, and it separates 4 from 10. The independent replay below checks the pattern count and entire residue table.

## Lower bounds

Let T be the periodic background and C the full rule, including exceptions. Five common-wheel witness pairs force the following edges in the conflict graph on values of gap 10. The first four are entire infinite progressions with stride (W=31\#), and the last is a single exact pair:
```
2  -- 47 + kW
4  -- 51 + kW
10 -- 69 + kW
16 -- 45 + kW
4  -- 10
```
For each progression, only the named free value is replaced (at every occurrence). The formal gram match persists. All physical offsets agree with the seed modulo primes through 31, and there are at most 32 distinct required sites. Leading-value checks for each progression use the linear forms (a+b t) in (t\ge0), through the first failure of each word. The replay verifies that no absolute-difference sign switches in any of these computations: each argument of an absolute value has the same sign at (t=0) and as (t) grows, allowing a zero at the endpoint. Thus both witness depths stay fixed along the progression.

For any proposed period (m<5), (gcd(m,W)\mid 69-51=18). So the progressions incident to 4 and 10 meet the same background residue modulo (m) infinitely often. This forces (C(4)=C(10)), contradicting their witness edge. At period 5, the progression incident to 2 forces the exception (C(2)=1-T(2)). The incident progressions at 4, 10 and 16 force respectively (C(4)=1-T(1), C(10)=1-T(4), C(16)=1-T(0)). The edge 4--10 means (T(1)\ne T(4)). If neither 10 nor 16 were an exception, then (T(0)=1-T(4)) and (T(1)=1-T(0)), a contradiction. Thus the second exception is required at 10 or 16, giving the sharp count.

This is a wheel-model decoding theorem. It does not certify consecutive prime realizations or the prime-2 wall.

## Replay

```js
function collect(k,w,P){
 let out=new Map(),idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k);
 function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));}
 for(const h of perm(H)){
  const B=idx.slice();h.forEach((x,i)=>B[k+i]=x);
  let diff=idx.slice(0,w-k+1).filter(i=>B.slice(i,i+k).some((x,j)=>x!==i+j));
  if(!diff.length)continue;
  function visit(i,used,M){
   if(i===diff.length){
    let C=B.map(x=>M[x]);if(M.every((x,j)=>x===C[j]))return;
    let t=new Map();function can(i){if(!t.has(i))t.set(i,t.size);return t.get(i);}
    let X=M.map(can),Y=C.map(can);
    out.set(X.join()+"/"+Y.join(),[X,Y,t.size]);return;
   }
   for(let z=0;z<diff.length;z++)if(!(used>>z&1)){
    let T=M.slice(),ok=true;
    for(let b=0;b<k;b++){
     let p=T[diff[i]+b],q=T[B[diff[z]+b]];if(p===q)continue;
     if(p<k&&q<k&&P[p]!==P[q]){ok=false;break;}
     let u=Math.min(p,q),v=Math.max(p,q);for(let j=0;j<w;j++)if(T[j]===v)T[j]=u;
    }
    if(ok)visit(i+1,used|1<<z,T);
   }
  }
  visit(0,0,idx.map((i)=>i<k?P.indexOf(P[i]):i));
 }
 return [...out.values()];
}function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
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

function expand(C,k){
 const out=new Map();
 for(const [A,B,n] of C){let named=new Set(A.slice(0,k)).size;
  const c=Array.from({length:named},(_,i)=>i);
  function visit(i,m){if(i===n){const X=A.map(x=>c[x]),Y=B.map(x=>c[x]);if(X.some((x,j)=>x!==Y[j]))out.set(X.join()+"/"+Y.join(),[X,Y,m+1]);return;}
   for(let j=0;j<=m+1;j++){c[i]=j;visit(i+1,Math.max(m,j));}
  }visit(named,named-1);
 }return [...out.values()];
}
function bank(C,P,p,k){
 let out=[];
 const E=expand(C,k);
 for(let [A,B,n] of E){
  if(![3,5].every(q=>ad(A,B,n,q,P.map(x=>x%q),false)))continue;
  const i=A.findIndex((x,i)=>x!==B[i]), root=Array(n).fill(-1);
  P.forEach((x,j)=>root[A[j]]=x);
  function go(t,R,V){if(t===i+1){
    if(p.every(q=>ad(A,B,n,q,R.map(x=>x%q),false)))out.push({A,B,n,R,V});return;
  }
  for(let x of ex(R))if((V[A[t]]===-1||V[A[t]]===x)&&!V.some((y,j)=>x===y&&j!==A[t])){
    let w=V.slice();w[A[t]]=x;go(t+1,[...R,x],w);
  }}
  go(k,P,root);
 }return out;
}
function hist(a,k){return a.slice(k-1).map((_,i)=>a.slice(i,i+k).join(",")).sort().join("|");}
function variants(z,k,P=[]){let {A,R,n}=z,h=hist(A,k),U=new Map;
for(const mid of perm(A.slice(k,-k))){let B=[...A.slice(0,k),...mid,...A.slice(-k)];
if(hist(B,k)===h&&P.every(p=>ad(A,B,n,p,R.map(x=>x%p),false)))U.set(B.join(),B);
}
return [...U.values()];
}
const P=[[1,2,4,8,16],[1,2,4,8,12],[1,2,4,8,10],[1,2,4,8,6],[1,2,4,6,2],[1,2,4,6,8]];
const Z=P.flatMap(p=>bank(collect(5,15,p),p,[3,5,7],5));
if(Z.length!==22)throw Error("templates");
const f=x=>x!==2&&[0,2,6,10,14].includes(x%15);
const g=x=>x===2||x===16||x%5===4;
const R=new Map();
for(const {A,B,V,n} of Z){
 const x=A[9], y=B[9], v=V[y];
 if(v<0)throw Error("unmarked second gap");
 if(V[x]>=0){if(V[x]!==4||v!==10||[f,g].some(h=>h(V[x])===h(v)))throw Error("fixed edge");continue;}
 if(!R.has(v))R.set(v,new Set());
 for(let q=0;q<15;q++){
  const ok=[3,5].every(p=>{
   const a=V.map(t=>t<0?-1:t%p);a[x]=q%p;
   function mask(w){let s=0,h=1;for(let i of w){s=(s+a[i])%p;h|=1<<s;}return h}
   function fill(i){if(i===n)return mask(A)!==(1<<p)-1&&mask(B)!==(1<<p)-1;
    if(a[i]>=0)return fill(i+1);for(let r=0;r<p;r++){a[i]=r;if(fill(i+1)){a[i]=-1;return true;}}a[i]=-1;return false;}
   return fill(0);
  });
  if(ok){
   R.get(v).add(q);
   for(let w of [q,q+15,q+30])if(w>0&&w!==v&&!V.includes(w)&&[f,g].some(h=>h(v)===h(w)))throw Error("residue edge");
  }
 }
}
if(String([2,4,8,10,16].map(v=>[...R.get(v)].join()))!=="2,6,14,9,0")throw Error("table");

const pairs=[[2,47,[1,2,4,8,16,2,4,8,16,47,4,8,16,2,4],[1,2,4,8,16,47,4,8,16,2,4,8,16,2,4]],[4,51,[1,2,4,8,16,2,4,8,16,51,8,16,2,4,8],[1,2,4,8,16,51,8,16,2,4,8,16,2,4,8]],[10,69,[1,2,4,8,10,8,10,8,10,69,8,10,8,10,2],[1,2,4,8,10,8,10,69,8,10,8,10,8,10,2]],[16,45,[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2]],[4,10,[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1]]];
function depth(w){let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));j++;}return j}
function off(w){let s=0;return [0,...w.map(x=>s+=2*x)]}
function lead(w,x,d){
 let v=w.slice(0,d+1).map(y=>y===x?[x,1]:[y,0]);
 while(v.length>1){let z=[];for(let j=1;j<v.length;j++){let a=v[j][0]-v[j-1][0],b=v[j][1]-v[j-1][1];
 if(a*b<0)throw Error("sign not stable");
 z.push(a<0||(a===0&&b<0)?[-a,-b]:[a,b]);}v=z;}
 return v[0];
}
const ps=[2,3,5,7,11,13,17,19,23,29,31];
for(const [x,y,a,b] of pairs){
 const dx=depth(a),dy=depth(b),u=[...new Set([...off(a),...off(b)])];
 if(String([a[9],b[9]].sort((a,b)=>a-b))!==String([x,y])||dx===dy||u.length>32||
 ps.some(p=>new Set(u.map(t=>t%p)).size===p)||hist(a,5)!==hist(b,5)||
 String(a.slice(0,5))!==String(b.slice(0,5))||String(a.slice(-5))!==String(b.slice(-5)))throw Error("example");
 if(x===4&&y===10)continue;
 for(const w of [a,b])for(let i=0,D=depth(w);i<=D;i++){
 const [g,m]=lead(w,y,i);if(i<D?(g!==1||m!==0):(g===1||g<1&&m!==0||g>1&&m<0))throw Error("pump");
 }
}
```
