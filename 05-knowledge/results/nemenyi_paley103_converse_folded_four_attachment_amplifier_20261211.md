# Paley(103) separates equal-zeta triangles at four outside vertices after converse folding

The [Paley(31) equal-zeta construction](https://github.com/eliottcassidy2000/math/commit/9a546e35db0acb3a1953cd78b7b159541cb37835) detects a marked difference with two outside vertices even after folding by converse. The [Paley(59) construction](https://github.com/eliottcassidy2000/math/commit/6681e57422f4c03c5cbb0b28b15783e55d236f92) delays directed detection to three outside vertices. In Paley(103), the marks \(S=(0,1,5)\) and \(T=(0,1,24)\) have an exact **four-attachment delay after converse folding**, while their directed three-attachment decks already differ. The Legendre cubics have 100 points each, with different \(j\)-values 89 and 58.

## Pointed skeleton computation

A cyclic marking orders its three points up to rotation. Outside attachments are encoded by the incoming three-bit mark types and by all arcs among the outside vertices. The directed deck uses cyclic mark rotations and arbitrary relabeling of the outside vertices. The folded deck additionally identifies full reversal, reordering the marks back into a cyclic order.

The directed attachment decks agree through two outside vertices. At three their difference is purely converse-odd (216 oriented cells differ, but each is canceled by its converse cell). At four, one folded class occurs **1848** times over \(S\) and **1884** over \(T\). Its prime strong seven-vertex quotient has the marks first and outneighbor bitmasks \([10,4,1,86,7,31,55]\). The replay restricts the four-outside enumeration to this class's possible mark-type multisets: either three type-zero vertices and one singleton type, or the converse pattern of three type-seven vertices and one doubleton type. Canonicalization then isolates the stated class exactly.

## Exact motif amplification and an iterative wrapper

Take equal-order, individually self-converse children \(A,B\) with first directed motif discrepancy at \(d\), witnessed by a strong \(d\)-point tournament \(F\). Let \(X,Y\) be the two Paley substitutions using \(B\) on the marks and \(A\) elsewhere. Their first **ordinary and strong converse-folded motif discrepancies** are at \(r=3d+4\).

Expand the marked children as the \(A\) deck plus \(\Delta=D(B)-D(A)\). Fewer than three difference factors cancel by affine-square transitivity on vertices and arcs. The other terms start at \(3d\). For at most three outside slots, equal folded pointed decks suffice because both constituent decks and their difference are invariant under simultaneous converse; the inserted motif choices can all be reversed together. This also cancels all terms at \(r\) using fewer than four outside slots. The remaining terms at \(r\) have exactly \(d\) vertices in each marked slot and four singletons outside. Substituting \(F\) into the witness's three marked slots gives a strong motif whose marked blocks are intrinsic as the only nonsingleton maximal proper modules: prime quotient rules out a module covering some but not all slots, and strong quotient rules out a proper module touching every slot. The folded motif gap is \(-36|A|^4\Delta(F)^3\). This remains valid if \(F\) is not self-converse, because its converse has the same gap and the folded motif is counted once for each actual subset.

To iterate with self-converse children, apply the wrapper \(C_3[X,X^{\rm op},Q]\), and similarly to \(Y\), where \(Q\) is a fixed self-converse board of the same order as \(X\). These boards are self-converse by transposing the first two outer slots after reversal. The raw substitutions already agree through \(r-2\) by the directed two-attachment match. Their leading possible discrepancy at \(r-1\) is converse-odd, say \(P\). It cancels in the wrapper as \(P+P^{\rm op}=0\). At \(r\), the only mixed leftover from \(P\) attaches one singleton; each changed slot has one in-neighbor and one out-neighbor of equal size, so those contributions cancel as well. The strong folded witness at \(r\) survives inside the two changed children: a strong motif cannot straddle two slots with a one-way seam, and touching all three with a discrepancy would require at least \(r+1\) vertices. Thus the wrapped boards first differ at \(r\), including strong motifs, and can be substituted again. This increases the additive delay, not the best known asymptotic exponent.

## Exact replay

~~~js
function attachments(p,M){
 const R=new Uint8Array(p);
 for(let i=1;i<p;i++)R[i*i%p]=1;
 const ar=(a,b)=>R[(b-a+p)%p];
 const rot=x=>((x<<1)&7)|(x>>2);
 const can=(x,y)=>Math.min((x<<3)|y,(rot(x)<<3)|rot(y),(rot(rot(x))<<3)|rot(rot(y)));
 const O=[];
 for(let v=0;v<p;v++)if(!M.includes(v))O.push([v,M.reduce((t,m,i)=>t|(ar(m,v)<<i),0)]);
 const first=Array(8).fill(0),pair=Array(64).fill(0);
 for(const [x,a] of O){
  first[Math.min(a,rot(a),rot(rot(a)))]++;
  for(const [y,b] of O)if(ar(x,y))pair[can(a,b)]++;
 }
 return [first.join(","),pair.join(",")];
}

function three(p,M){
 const R=new Uint8Array(p);for(let i=1;i<p;i++)R[i*i%p]=1;
 const ar=(a,b)=>R[(b-a+p)%p],rot=x=>((x<<1)&7)|(x>>2);
 const O=[];for(let v=0;v<p;v++)if(!M.includes(v))O.push([v,M.reduce((t,m,i)=>t|(ar(m,v)<<i),0)]);
 const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],D=new Map();
 for(let x=0;x<O.length;x++)for(let y=x+1;y<O.length;y++)for(let z=y+1;z<O.length;z++){
  const L=[O[x],O[y],O[z]];let key=1e6;
  for(const p of P){
   const [a,b,c]=p.map(j=>L[j]);const t=ar(a[0],b[0])+2*ar(a[0],c[0])+4*ar(b[0],c[0]);
   let A=a[1],B=b[1],C=c[1];for(let k=0;k<3;k++){key=Math.min(key,t+8*(A+8*B+64*C));A=rot(A);B=rot(B);C=rot(C);}
  }
  D.set(key,(D.get(key)??0)+1);
 }
 return D;
}
function sc(code){
 const A=Array.from({length:6},()=>Array(6).fill(0));
 for(let i=0;i<3;i++)A[i][(i+1)%3]=1;
 for(let i=0;i<3;i++){const s=(code>>(3+3*i))&7;for(let j=0;j<3;j++){A[j][i+3]=(s>>j)&1;A[i+3][j]=1-A[j][i+3];}}
 for(const [b,i,j] of [[0,3,4],[1,3,5],[2,4,5]]){A[i][j]=(code>>b)&1;A[j][i]=1-A[i][j];}
 let key=9999;
 const P=[[3,4,5],[3,5,4],[4,3,5],[4,5,3],[5,3,4],[5,4,3]];
 for(const [x,y,z] of P)for(let i=0;i<3;i++){
  let b=(A[y][x])+2*A[z][x]+4*A[z][y];
  for(const [k,u] of [x,y,z].entries())for(let j=0;j<3;j++)b+=A[u][(i+3-j)%3]<<(3+3*k+j);
  key=Math.min(key,b);
 }
 return key;
}
function curve(p,t){
 const R=new Uint8Array(p);for(let i=1;i<p;i++)R[i*i%p]=1;
 const mod=x=>((x%p)+p)%p,invert=x=>{let j=1;while(mod(x*j)!==1)j++;return j;};
 let s=0;for(let x=0;x<p;x++){let a=mod(x*(x-1)*(x-t));s+=a?2*R[a]-1:0;}
 return [p+1+s,mod(256*mod(1-t+t*t)**3*invert(mod(t*t*(1-t)**2)))];
}
function four(p,M){
 const R=new Uint8Array(p);for(let i=1;i<p;i++)R[i*i%p]=1;
 const ar=(a,b)=>R[(b-a+p)%p],rot=x=>((x<<1)&7)|(x>>2),
 rev=x=>7^(x&1)^((x&2)<<1)^((x&4)>>1);
 const O=Array.from({length:8},()=>[]);
 for(let v=0;v<p;v++)if(!M.includes(v))O[M.reduce((t,m,i)=>t|(ar(m,v)<<i),0)].push(v);
 function perms(X){return X.length?X.flatMap(x=>perms(X.filter(y=>y!==x)).map(Y=>[x,...Y])):[[]];}
 const P=perms([0,1,2,3]),D=new Map();
 for(const [b,ms] of [[0,[1,2,4]],[7,[3,5,6]]]){
  const W=O[b];
  for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)for(let k=j+1;k<W.length;k++)
   for(const a of ms)for(const z of O[a]){
    const vertices=[W[i],W[j],W[k],z],types=[b,b,b,a];
    let key=1e7;
    for(const q of P){
     let c=0,d=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)c|=ar(vertices[q[i]],vertices[q[j]])<<d++;
     let T=q.map(i=>types[i]),S=T.map(rev);
     for(let w=0;w<3;w++){
      key=Math.min(key,c+64*T.reduce((s,t,k)=>s+t*8**k,0),(63^c)+64*S.reduce((s,t,k)=>s+t*8**k,0));
      T=T.map(rot);S=S.map(rot);
     }
    }
    D.set(key,(D.get(key)??0)+1);
   }
 }
 return D;
}
function inspect4(code){
 const A=Array.from({length:7},()=>Array(7).fill(0));
 for(let i=0;i<3;i++)A[i][(i+1)%3]=1;
 for(let i=0;i<4;i++){const s=(code>>(6+3*i))&7;for(let j=0;j<3;j++){A[j][i+3]=(s>>j)&1;A[i+3][j]=1-A[j][i+3];}}
 let b=0;for(let i=3;i<7;i++)for(let j=i+1;j<7;j++){A[i][j]=(code>>b++)&1;A[j][i]=1-A[i][j];}
 const K=A.map((row,i)=>row.map((x,j)=>!!x||i===j));
 for(let z=0;z<7;z++)for(let i=0;i<7;i++)for(let j=0;j<7;j++)K[i][j]||=K[i][z]&&K[z][j];
 const prime=Array.from({length:126},(_,i)=>i+1).every(m=>{
  const S=Array.from({length:7},(_,i)=>i).filter(i=>m>>i&1);
  return S.length<2||A.some((row,i)=>!(m>>i&1)&&S.some(j=>row[j]!==row[S[0]]));
 });
 return [prime,K.every(a=>a.every(Boolean)),A.map(a=>a.reduce((s,x,i)=>s+(x<<i),0))];
}
const S=[0,1,5],T=[0,1,24],p=103;
if(JSON.stringify(attachments(p,S))!==JSON.stringify(attachments(p,T)))throw Error("directed two-deck");
const A=three(p,S),B=three(p,T);
const keys=[...new Set([...A.keys(),...B.keys()])],diff=x=>(A.get(x)??0)-(B.get(x)??0);
if(!keys.some(diff)||keys.some(x=>sc(sc(x))!==x||diff(x)+diff(sc(x))))throw Error("folded three-deck");
const D=four(p,S),E=four(p,T);
if(D.get(69)!==1848||E.get(69)!==1884||!inspect4(69).slice(0,2).every(Boolean))
 throw Error("folded four-deck");
console.log([curve(p,5),curve(p,24),keys.filter(diff).length,D.get(69),E.get(69),inspect4(69)]);
~~~
