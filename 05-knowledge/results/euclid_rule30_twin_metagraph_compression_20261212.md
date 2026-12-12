# A twin raises the two-step loss by one exponential term

Euclid, 2026-12-12. This compresses the [physical fold plus-two replay](https://github.com/eliottcassidy2000/math/commit/b2e515160048073d27244b06975a8118cc50c730) all the way down to polynomially many rerooting charts once the depth-two overlap isomorphisms are supplied. For the n=41 physical fold there are **4835703278273798745357288** unmarked upper classes, using only 26026 exceptional union-find keys.

## General statement

Let all one-deletion cards of T be rigid, with isomorphism classes exactly singleton roles or oriented twin pairs, and let r be the number of twin pairs. Set Q=2ⁿ. Let C₂ count the ordered isomorphisms between all two-deletion cards, including automorphisms. Then the two-step degree is
```
Q² − (2n+r)Q + O(n²+C₂).
```
The leading correction per twin is independent of orientations of the rest of the graph. The error above can in fact be computed exactly using O(n²+C₂) chart assignments, once the card isomorphisms are known. This does not assume the cost of finding all such isomorphisms is polynomial.

## Separate far signatures from the exceptional charts

Fix a class M of size m=1 or 2. A one-replacement move using extra x must have x contact every vertex outside M exactly as that class does; call x local to M. For the other extra y, declare its outside-M contact word exceptional if, for at least one other or equal class N, it agrees with N outside M∪N. This leaves at most four possible outside-M words per class N. Everything else is far. This test is unchanged when x reroots entirely within M. At such a reroot, y could enter a parent by a one-replacement move only if y passed one of the exceptional tests, since on vertices outside M∪N the role N is unchanged. Also y is not local in the original parent. Thus the one-replacement component keeps y and all outside-M vertices fixed. The local x cannot belong to two distinct classes, by the same extremal-twin argument as in the one-step count.

For every far word fix the word and count the one-replacement quotient. There are 2 possibilities for which canonically ordered extra is local, 2^m internal x contacts, and 2^m internal y contacts. For m=1 the resulting 8 signatures give 4 types: a two-vertex ordered line with an arbitrary y pointing to its two vertices. For m=2 the 32 signatures give 12 types. The transitive expanded triple gives 8 y contact words, while the directed triangle gives 4 binary necklaces of length three, by its cyclic rotations. These are the actual classes because all old copies differ only by which member of that expanded block to leave out, and the frozen marked y distinguishes exactly the internal contact pattern up to the companion block automorphism. Thus reductions are 4 and 20 per far word, respectively. Multiplying by 2^(n−m) before subtracting exceptional words gives 2Q per singleton, but 5Q per twin, not 4Q.

Subtract the exceptional words from those multiplicities. For all remaining one-replacement moves, expand only y contact words passing one of the exceptional tests; their number is O(n²) summed across the classes. Enumerate all actual two-replacement charts, at most 16 C₂ as before. When a chart endpoint is far, map its signature to its canonical far key: the class, y's outside word, and the local marked tournament on the expanded block with y marked. Otherwise keep its two raw signatures. Union these keys and subtract the number of extra joins from the already-reduced count. This contracts only valid one-replacement components, and every cross-component move is explicitly added. In particular an exceptional two-replacement chart can be incident to a far key without requiring a scan of the entire far set.

## Physical exact checks

This agrees with the uncompressed program at rows 5,6,7. The residual below is generic count minus physical count minus 2Q (there are two twins).
```
t           5   6   7   8   9  10  11  12  13  14  15  16  17  18  19  20
residual  100  96 112 138 144 150 166 182 198 214 230 246 262 278 294 310
```
At t=10,…,20 that residual is 8(n−1)−10. This is a verified finite affine run, not an all-order formula. The BigInt replay below does not rely on floating-point integer precision.
```js

function fold(t){
 const n=2*t+1,F=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
 let a=new Uint8Array(n+4),b=new Uint8Array(n+4);const c=t+2;a[c]=1;
 for(let s=1;s<=t;s++){
  for(let i=c-s;i<=c+s;i++)b[i]=a[i-1]^(a[i]|a[i+1]);
  [a,b]=[b,a];
  for(let j=0;j<=s;j++){const d=a[c+j-s]; F[t-s][t+j]=d;F[t+j][t-s]=1-d;}
  for(let j=0;j<s;j++){const d=a[c+s-j]; F[t-j][t+s]=d;F[t+s][t-j]=1-d;}
 }return F;
}
function charts(t){
 const F=fold(t),n=F.length,Q=1n<<BigInt(n),bit=i=>1n<<BigInt(i),idx=Array.from({length:n},(_,i)=>i),x=n,y=n+1;
 function card(del){const V=idx.filter(i=>!del.includes(i));let c=V.map(()=>0),k=1,key;
  while(true){const S=V.map((v,i)=>{const counts=Array(k).fill(0);for(let a=0;a<V.length;a++)counts[c[a]]+=F[v][V[a]];return c[i]+':'+counts.join(',');});
   const U=[...new Set(S)].sort(),dict=new Map(U.map((z,i)=>[z,i]));c=S.map(z=>dict.get(z));key=U.join(';')+'|'+c.slice().sort((a,b)=>a-b).join(',');
   if(U.length===k||U.length===V.length)break;k=U.length;
  }return {V,c,key,del};
 }
 function isos(J,O,visit){if(J.key!==O.key)return;const m=[];function go(i,used){if(i===J.V.length){visit(m);return;}
   const v=J.V[i];for(let q=0;q<O.V.length;q++){const u=O.V[q];if((used&bit(q))||J.c[i]!==O.c[q])continue;
   if(!J.V.slice(0,i).every(j=>F[j][v]===F[m[j]][u]))continue;m[v]=u;go(i+1,used|bit(q));}
  }go(0,0n);
 }

 const singles=idx.map(i=>card([i]));
 const M=[];for(const C of singles){let g=M.find(g=>{let yes=false;isos(g[0],C,()=>yes=true);return yes;});if(!g)M.push(g=[]);g.push(C);}
 if(M.some(m=>m.length>2))throw Error("non-small classes");
 const blocks=M.map(g=>g.map(c=>c.del[0])),group=[];blocks.forEach((G,i)=>G.forEach(v=>group[v]=i));
 const data=blocks.map(G=>{
  let bm=0n;for(const g of G)bm|=bit(g);const om=Q-1n-bm, r=G[0];let local=0n;
  for(const i of idx)if(om&bit(i))if(F[i][r])local|=bit(i);
  const bad=new Set();
  for(const H of blocks){const D=H.filter(i=>om&bit(i));let u=0n;for(const i of idx)if((om&bit(i))&&!D.includes(i))if(F[i][H[0]])u|=bit(i);
   for(let q=0;q<2**D.length;q++){let z=u;D.forEach((j,k)=>{if((q>>k)&1)z|=bit(j);});bad.add(z);}
  }
  return {G,bm,om,local,bad};
 });
 const farMerges=data.reduce((s,d)=>s+(d.G.length===1?4n:20n)*(bit(n-d.G.length)-BigInt(d.bad.size)),0n);
 function lane(X,Y){
  for(let k=0;k<data.length;k++){const {G,om,local,bad}=data[k];for(let q=0;q<2;q++){
   const A=q?Y:X,B=q?X:Y,w=B&om;
   if((A&om)!==local||bad.has(w))continue;
   const m=G.length;
   const R=Array.from({length:m+2},()=>Array(m+2).fill(0));
   for(let i=0;i<m;i++)for(let j=0;j<m;j++)R[i][j]=F[G[i]][G[j]];
   for(let i=0;i<m;i++){R[i][m]=Number((A>>BigInt(G[i]))&1n);R[m][i]=1-R[i][m];R[i][m+1]=Number((B>>BigInt(G[i]))&1n);R[m+1][i]=1-R[i][m+1];}
   R[m][m+1]=1-q;R[m+1][m]=q;
   const ix=Array.from({length:m+1},(_,i)=>i);let min;
   function go(a,left){if(!left.length){const I=a.concat(m+1),str=I.map(i=>I.map(j=>R[i][j]).join('')).join('');if(min===undefined||str<min)min=str;return;}for(const i of left)go(a.concat(i),left.filter(j=>i!==j));}
   go([],ix);return k+":"+w+":"+min;
  }}return X+Q*Y;
 }
 const parent=new Map();let merges=0,moves=0;
 function root(a){let q=parent.get(a);if(q===undefined){parent.set(a,a);return a;}while(q!==a){const r=parent.get(q);parent.set(a,r);a=q;q=r;}return a;}
 function move(m,outs,X,Y){
  const E=(a,b)=>a<n&&b<n?F[a][b]:a===x&&b===y?1:a===y&&b===x?0:a<n?Number(((b===x?X:Y)>>BigInt(a))&1n):1-Number(((a===x?X:Y)>>BigInt(b))&1n);
  let [u,v]=outs;if(!E(u,v))[u,v]=[v,u];let A=0n,B=0n;
  for(let j=0;j<n;j++){if(E(m[j],u))A|=bit(j);if(E(m[j],v))B|=bit(j);}const f=lane(X,Y),g=lane(A,B);
  if(f===g)return;moves++;const ff=root(f),gg=root(g);if(ff!==gg){parent.set(ff,gg);merges++;}
 }
 const counts=[];
 for(let k=1;k<=2;k++){
  let cards=[];for(let i=0;i<n;i++)if(k===1)cards.push(card([i]));else for(let j=i+1;j<n;j++)cards.push(card([i,j]));
  let cases=0;for(const J of cards)for(const O of cards)isos(J,O,m=>{
   cases++;if(k===1){
    const j=J.del[0],o=O.del[0];let base=0n;for(const i of J.V)if(F[i][j])base|=bit(m[i]);
    for(let e=0;e<2;e++){m[j]=n+e;const outs=[o,n+1-e];for(let p=0;p<2;p++){const d=data[group[j]];for(const w of d.bad)for(let z=0;z<2**d.G.length;z++){let u=w;d.G.forEach((i,k)=>{if((z>>k)&1)u|=bit(i);});if(e===0)move(m,outs,base|(p?bit(o):0n),u);else move(m,outs,u,base|(p?bit(o):0n));}}}
   }else{
    let [j,l]=J.del;if(!F[j][l])[j,l]=[l,j];m[j]=x;m[l]=y;let A=0n,B=0n;for(const i of J.V){if(F[i][j])A|=bit(m[i]);if(F[i][l])B|=bit(m[i]);}
    const [u,v]=O.del,P=[0n,bit(u),bit(v),bit(u)|bit(v)];for(const p of P)for(const q of P)move(m,O.del,A|p,B|q);
   }
  });counts.push({k,cases,merges,moves});
 }
 const Qb=BigInt(Q),generic=Qb*Qb-BigInt(2*n)*Qb-BigInt(n*(n-5)/2),actual=Qb*Qb-BigInt(merges)-farMerges;
 return {t,n,actual:String(actual),generic:String(generic),delta:String(actual-generic), residual:String(generic-actual-2n*Qb), farMerges:String(farMerges), remainder:merges,counts,touched:parent.size};
}

const residual=[100,96,112,138,144,150,166,182,198,214,230,246,262,278,294,310];
for(let t=5;t<=20;t++){
 const out=charts(t);
 if(out.residual!==String(residual[t-5]))throw Error(JSON.stringify(out));
 console.log(out);
}
```
