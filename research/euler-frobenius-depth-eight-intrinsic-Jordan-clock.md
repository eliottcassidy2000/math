# At depth eight the oriented switching class intrinsically determines its Jordan clock

Combine [affine rigidity of the repaired support](https://github.com/eliottcassidy2000/math/blob/3ade4ecb0eebd51f05d6a7e0774b52794a75c93a/research/frobenius-dyadic-support-graph-affine-rigidity.md) with [the depth-eight clock-normalizer census](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/frobenius-depth-eight-unmarked-jordan-generator-census.md). At depth eight, every isomorphism between maximal repaired full-rank charts that preserves orientation modulo switching, or does so after global converse, normalizes the Jordan cyclic group **in its linear part**. No affine hypothesis on the isomorphism is needed. Consequently the exact counts under arbitrary vertex relabeling plus switching are **4096**, or **2048** after identifying converse. The count is on this family of charts, not on all partial tournaments.

Fix the canonical high form q and its repaired support. The high forms are one orbit under allowed relabelings centralizing the clock, so no generality is lost by fixing q. Support rigidity gives V⋊G, G={P∈O(q):P(t⁴V)=t⁴V}. Translations are already switching symmetries, so any candidate isomorphism between chart classes gives some P∈G after composing by a translation. Every class admits J as a pure switching symmetry. If P takes one class to another (possibly with converse), the target class must also admit T=PJP^(-1) as a pure switching symmetry: conjugation cancels the global reversal sign. It suffices to show that no chart admits any other cyclic subgroup among these conjugates. Test one odd generator for each conjugate cyclic subgroup; existence of one generator as a pure symmetry is equivalent to existence of them all.

The following exact replay finds |G|=172032 and 2688 conjugate subgroups. For each of the other 2687 it finds an inconsistent sign equation system. There are only 16 unknown Jordan-orbit signs and 8 linear-character bits. The inhomogeneous term uses the same cocycle and root-fixed extension lift as in the linked normalizer census. The necessity of that equation system does not require T to normalize J: lifting T to the signed extension is possible if it is a chart symmetry, because T normalizes the translation group, and all such lifts of T differ by a linear character. The test imposes its equation independently at every active direction. The finite calculation therefore proves the clock constraint for every chart in the family, not just individual random orientations.

```js
const n=8,N=256, basis=Array.from({length:n},(_,i)=>1<<i);
const rows=[216,72,56,24,16,0,0,0];
const par=x=>{x^=x>>>4;return 0x6996>>(x&15)&1};
const C=(x,y)=>basis.reduce((a,b,i)=>(x&b)?a^par(rows[i]&y):a,0);
const q=Uint8Array.from({length:N},(_,x)=>C(x,x));
const S=Array.from({length:N},(_,x)=>x).filter(x=>q[x]&&(x&-x)!==16);
const J=x=>(x^(x<<1))&255;
function form(P){const R=basis.map((x,i)=>basis.reduce((z,y,j)=>
 z|((j>i?(C(P(x),P(y))^C(x,y)):0)<<j),0));
 return x=>basis.reduce((z,y,i)=>x&y?z^par(R[i]&x):z,0);}
const O=new Int32Array(N).fill(-1),z=new Uint8Array(N), hj=form(J);
let o=0;for(const x of S)if(O[x]<0){let y=x,h=0;do{
 O[y]=o;z[y]=h;h^=hj(y)^(y>>7);y=J(y);
}while(y!==x);if(h)throw Error("Jordan lift");o++;}
const key=a=>a.join(","), B=(x,y)=>q[x^y]^q[x]^q[y];
const apply=(a,x)=>basis.reduce((s,v,i)=>x&v?s^a[i]:s,0);
function canon(T){let ts=T,b=key(T);for(let k=2;k<8;k++){
 ts=ts.map(x=>apply(T,x));if(k&1){const s=key(ts);if(s<b)b=s;}
}return b;}
const choices=basis.map((v,i)=>Array.from({length:N-1},(_,x)=>x+1)
 .filter(x=>(i<4||!(x&15))&&q[x]===q[v]));
const cols=Array(n),uniq=new Map(), inv=new Uint8Array(N);
let total=0;
function go(i){
 if(i<0){
  total++;for(let x=0;x<N;x++)inv[apply(cols,x)]=x;
  const T=basis.map(e=>apply(cols,J(inv[e]))), k=canon(T);
  if(!uniq.has(k))uniq.set(k,T);return;
 }
 outer:for(const x of choices[i]){
  for(let j=i+1;j<n;j++)if(B(x,cols[j])!==B(basis[i],basis[j]))continue outer;
  cols[i]=x;go(i-1);
 }
}
go(7);
const our=canon(basis.map(J));
let bad=0;for(const [k,a] of uniq){
 if(k===our)continue;
 const T=x=>apply(a,x), h=form(T), sys=new Map();let fail=false;
 for(const x of S){
  const y=T(x);if(O[y]<0)throw Error("support");
  let row=((1<<O[x])^(1<<O[y]))|(x<<o), b=h(x)^z[x]^z[y];
  while(row){const j=31-Math.clz32(row);
   if(!sys.has(j)){sys.set(j,[row,b]);break;}
   const [m,t]=sys.get(j);row^=m;b^=t;
  }
  if(!row&&b){fail=true;break;}
 }
 if(fail)bad++;
}
if(String([o,total,uniq.size,bad])!=="16,172032,2688,2687")
 throw Error(String([o,total,uniq.size,bad]));
```

A last basis column in W is allowed every nonzero multiple of 16, including 16; otherwise the stabilizer enumeration would miss elements. Independence of candidate columns needs no separate test: the full nonsingular polar matrix is preserved, forcing injectivity. The method uses only the finite canonical depth-eight fixture; an intrinsic clock theorem in larger depths remains open.
