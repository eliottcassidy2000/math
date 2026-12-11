# Two Paley triangle attachments have a three-coordinate skew block

**PROVED.** A cyclic marking in Paley(\(p\)), \(p\equiv3\bmod4\), has a complete **ordered-root** two-attachment signature consisting of its split elliptic trace \(\tau\) and a vector \(w=(a,b,c)\) of three integer skew reads. If the three marked roots are left unnamed, the directed attachment deck through two outside vertices reads exactly \((\tau,a+b+c)\). If converses are also identified, it reads exactly \((\tau^2,a+b+c)\). This is more than the [one-attachment trace](https://github.com/eliottcassidy2000/math/commit/93a68354593ede299492d51b77392e9ba58083c0), but not enough to recover the elliptic \(j\)-invariant.

## 1. The four low columns are determined

Normalize the directed cycle by an affine map with square multiplier to \(0\to1\to\lambda\to0\); put \(R=(0,1,\lambda)\) and \(U=\mathbb F_p\setminus R\). Let \(D(x,y)=\chi(y-x)\) and write \(D_U\) for its principal submatrix. For \(I\subseteq R\) put \(f_I(x)=\prod_{r\in I}\chi(x-r)\) on \(U\). In particular \(v_r=f_{\{r\}}\). Write
\[
 M_I=\sum_{x\in U}f_I(x),\qquad K_{IJ}=\langle f_I,D_U f_J\rangle .
\]
The one-point moments are \(M_\varnothing=p-3\), \(M_I=0\) for \(1\le |I|\le2\), and \(M_R=-\tau\), by the cyclic marking and the cubic character sum. The elementary identity \(D^2=J-pI\) follows from the quadratic pair sum (\(J\) is the all-ones matrix). Since the full-field extension of \(v_r\) is the negative of column \(r\) of \(D\), restriction gives
\[
 D_U 1=\sum_{r\in R}v_r,\qquad
 D_U v_i=-1+\sum_{r\in R}\chi(r-i)v_r .
\]
Thus the four columns of \(K\) with \(|J|\le1\) are determined by the \(M_I\), since \(f_I f_J=f_{I\triangle J}\). Their four rows follow by skew symmetry.

The complete directed two-attachment table counts \(x\to y\) by their two sign triples. Its symmetric part is fixed by the one-point occupancies (remove \(x=y\)); its antisymmetric part is the inverse Walsh transform of \(K\) in both sign triples. So the only unknown block has indices \(|I|\ge2\).

## 2. The projective involutions force three parameters

Use the four projective anchors \(R\cup\{\infty\}\). Lift \(I\subseteq R\) to the odd anchor subset \(\widehat I\) by adjoining \(\infty\) iff \(|I|\) is even. The high indices are precisely the complements of single anchors. Order that block by missing anchor \((\infty,0,1,\lambda)\).

For \(i\in R\), with other roots \(j,k\), the involution
\[
 g_i(x)=i+\frac{(i-j)(i-k)}{x-i}
\]
swaps \(\infty,i\) and \(j,k\). Put \(u=(i-j)(i-k)\). In a cyclic marking \(\chi(u)=-1\), so \(\chi(\det g_i)=\chi(-u)=1\). The four constants \(c_r\) for the linear factors are
\[
 c_\infty=1,\quad c_i=-1,\quad c_j=\chi(i-j),\quad c_k=\chi(i-k);
\]
here \(g_i(x)-j=(i-j)(x-k)/(x-i)\), and similarly for \(k\). Each numerator character is the permuted anchor factor times its constant, with \(\chi(x-\infty)\) interpreted as 1. The edge character transforms by the two denominator signs \(\chi(x-i)\chi(y-i)\). Therefore the transformed \(f_I\) times its one edge denominator sign is \(f_{\pi(\widehat I)\setminus\{\infty\}}\) multiplied by \(\prod_{r\in\widehat I}c_r\). On the high block this product equals the constant at the missing anchor, because the product of all four constants is 1.

Consequently for its high block \(W\), \(W_{rs}=c_rc_s W_{\pi(r)\pi(s)}\). Applying \(g_0,g_1\) and skew symmetry yields exactly the shape
\[
 W=\begin{pmatrix}
 0&a&b&c\\
 -a&0&c&-b\\
 -b&-c&0&a\\
 -c&b&-a&0
 \end{pmatrix},\qquad
 W^2=-(a^2+b^2+c^2)I_4.
\]
Thus the ordered-root deck determines \((\tau,w)\), and conversely. This is a structural parametrization, not a claim that all triples of integers occur.

## 3. What the two forgetful maps retain

Forgetting root names averages the table over the three cyclic rotations, hence cyclically permutes the three entries of \(w\) before averaging. The complete rotation-averaged table and orbit totals determine each other: an orbit average is the orbit sum divided by its size. The averaged high block has every parameter equal to \(s/3\), where \(s=a+b+c\). Therefore the two-attachment deck with cyclic roots unnamed is exactly \((\tau,s)\) at fixed \(p\).

Taking the converse and restoring the cyclic order exchanges two roots, negates every attachment sign and reverses the outside edge. Each entry in the first row of \(W\) pairs a three-factor read with a two-factor read, so the negation of the edge cancels the negation of the product. Thus \(\tau\) changes sign and \(w\) is permuted, with \(s\) invariant. In the converse-averaged table, the total for two all-positive or two all-negative outside types is
\[
 \binom{(p-3-\tau)/8}{2}+\binom{(p-3+\tau)/8}{2}.
\]
This recovers \(\tau^2\). At a given \(|\tau|\), the two traces can be aligned by taking a converse, and the low part of the averaged table is fixed. Its high block still reads \(s\). Hence the converse-folded criterion is exactly \((\tau^2,s)\).

There is also a useful integrality restriction. For two aligned equal-trace markings,
\[
 \Delta w\in32\{(m_1,m_2,m_3)\in\mathbb Z^3:m_1+m_2+m_3\equiv0\bmod2\}.
\]
For a sign triple \(z\), the high character vector is \((z_1z_2z_3)(1,z_1,z_2,z_3)\). The difference in the directed table is its pairing against \(\Delta W\) and the other high vector, divided by 128. For two sign triples of Hamming distance two the three coefficients, up to overall sign, are a single \(\pm4\) with two zeros, with each position realized. For distance one or three all three coefficients are \(\pm2\). Integrality gives the stated congruences (and they suffice for integrality of that difference table alone).

## 4. Small-prime certificates and a three-attachment test

Independent enumeration over primes through 251 finds 845 normalized cyclic markings and checks 3,006 equal-trace differences against the lattice condition. The primes showing distinct \(j\)'s with the same unnamed two-attachment read are
\[
 103,127,131,139,151,163,167,191,199,239,251 .
\]
In particular the [Paley(103) example](https://github.com/eliottcassidy2000/math/commit/6c8d92baeb6c3caa225c320ea698b9cc81c89caa) has \(w=(-100,92,92)\) and \((-68,-68,220)\), both \(s=84\), so equality here specifically uses forgetting the root names.

Requiring full ordered-root equality **after a cyclic alignment** leaves only 163 and 239 in that census. At 163, \(\lambda=5,7\) give \(\tau=16\) and \(j=46,158\), and their vectors \((-128,-160,-64)\), \((-64,-128,-160)\) align by a rotation. At 239, \(\lambda=13,114\) give \(\tau=-20\) and \(j=163,116\), with vectors \((-204,-140,-236)\) and \((-236,-204,-140)\). Unlike the earlier [Paley(59) two-attachment collision](https://github.com/eliottcassidy2000/math/commit/6681e57422f4c03c5cbb0b28b15783e55d236f92), these pairs already have different \(j\)'s at the stricter matching level.

For both pairs the same prime strong six-slot quotient (code 10 below) detects three outside vertices. At 163 the counts are 3291 versus 3299, or 5958 versus 5970 after folding with its converse. At 239 the counts are 8712 versus 8728, or 19050 versus 19098 folded. The prime quotient and mark-preserving block recognition give the same \(3d+3\) directed amplifier mechanism as the Paley(59) result, now on nonisomorphic elliptic curves in a single signed-trace class. The folded gap works for a self-converse strong input witness; no iteration with a self-converse output witness is claimed. This is a finite-field transport between marked tournament and elliptic observables, not an absolute shtuka or a Roth proof.

## 5. A precise obstruction to reading a Roth progression

At \(p=131\), the cyclic \(R=(0,1,2)\) is a three-term arithmetic progression. The cyclic \(R'=(0,1,10)\) is not: none of its points is the midpoint of the other two modulo 131. Nevertheless both have \(\tau=0\) and \(s=0\), with ordered vectors \((-96,192,-96)\) and \((-32,-32,64)\) and \(j=25,28\), respectively. Their entire unnamed directed two-attachment decks agree, and so do their converse folds. The replay verifies the two tables directly. Thus neither the elliptic zeta function nor even the full unnamed two-attachment read can identify a marked 3-term progression in the Paley encoding. The ordered-root block does distinguish this example. A Roth transfer needs more than those unnamed reads; this does not rule out methods retaining order or using richer data.

## Replay (Node.js)

The character-sum census is independent of the direct orbit counts on the listed controls. The last part verifies the strong prime witness and its folded partner by the actual three-attachment deck.

```js
const mod=(x,p)=>(x%p+p)%p;
const CUBE=a=>a*a*a, key=(a)=>a.join(",");
const cyc=a=>[a,[a[1],a[2],a[0]],[a[2],a[0],a[1]]].map(key).sort()[0];
function inv(x,p){let v=1;for(let e=p-2;e;e>>=1){if(e&1)v=v*x%p;x=x*x%p;}return v;}
function all(p){
 const chi=Array(p).fill(-1);chi[0]=0;
 for(let i=1;i<p;i++)chi[i*i%p]=1;
 const cf=x=>chi[mod(x,p)];
 const out=[];
 for(let l=2;l<p;l++)if(cf(l)===-1&&cf(l-1)===1){
  const t0=[],s0=[],s1=[],s2=[],pts=[];let trace=0;
  for(let x=0;x<p;x++)if(x!==0&&x!==1&&x!==l){
   const a=cf(x),b=cf(x-1),c=cf(x-l),z=a*b*c;
   pts.push(x);t0.push(z);s0.push(b*c);s1.push(a*c);s2.push(a*b);trace-=z;
  }
  const v=[0,0,0],n=pts.length;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const d=chi[pts[j]-pts[i]],x=t0[i],y=t0[j];
   v[0]+=d*(x*s0[j]-y*s0[i]);v[1]+=d*(x*s1[j]-y*s1[i]);v[2]+=d*(x*s2[j]-y*s2[i]);
  }
  const z=mod(1-l+l*l,p),den=l*l%p*((l-1)*(l-1)%p)%p;
  const jj=256*(CUBE(z)%p)*inv(den,p)%p;
  out.push({l,trace,jj,v});
 }
 return out;
}
let marks=0,lattice=0;
const hits=[],scalarHits=[];
for(let p=3;p<=251;p+=4)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0)){
 const raw=all(p), buckets=new Map(), scalar=new Map();marks+=raw.length;
 for(let i=0;i<raw.length;i++)for(let j=i+1;j<raw.length;j++)if(raw[i].trace===raw[j].trace){
  const dif=raw[i].v.map((x,k)=>x-raw[j].v[k]);
  if(dif.some(x=>x%32)||dif.reduce((a,b)=>a+b,0)%64)throw Error("FCC");
  lattice++;
 }
 for(const x of raw){
  const k=x.trace+":"+cyc(x.v);
  if(!buckets.has(k))buckets.set(k,new Map());
  const m=buckets.get(k);if(!m.has(x.jj))m.set(x.jj,x);
  const sk=x.trace+":"+x.v.reduce((a,b)=>a+b,0);
  if(!scalar.has(sk))scalar.set(sk,new Set());scalar.get(sk).add(x.jj);
 }
 const best=[...buckets.values()].sort((a,b)=>b.size-a.size)[0];
 if(best.size>1)hits.push([p,best.size,[...best.values()].slice(0,2)]);
 if([...scalar.values()].some(m=>m.size>1))scalarHits.push(p);
}
console.log({marks,lattice,hits,scalarHits});
function orbitDeck(p,l,fold){
 const chi=Array(p).fill(-1);chi[0]=0;
 for(let i=1;i<p;i++)chi[i*i%p]=1;
 const X=Array.from({length:p},(_,x)=>x).filter(x=>x!==0&&x!==1&&x!==l);
 const bits=x=>[0,1,l].reduce((u,r,i)=>u+(chi[mod(x-r,p)]===1?1<<i:0),0);
 const rot=u=>((u<<1)|(u>>2))&7;
 const sw=u=>(u&1)|((u&2)<<1)|((u&4)>>1);
 const a=Array(64).fill(0);
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
  let u=bits(X[i]),v=bits(X[j]);if(chi[X[j]-X[i]]!==1)[u,v]=[v,u];
  let z=64;
  for(let r=0;r<3;r++,u=rot(u),v=rot(v)){
   z=Math.min(z,8*u+v);
  }
  if(fold){
   [u,v]=[7^sw(v),7^sw(u)];
   for(let r=0;r<3;r++,u=rot(u),v=rot(v))z=Math.min(z,8*u+v);
  }
  a[z]++;
 }
 return a.join(",");
}
for(const [p,l,k,eq] of [[31,6,17,false],[103,5,24,true],[127,10,45,true],[131,2,10,true],[163,5,7,true],[239,13,114,true]]){
 for(const f of [false,true])if((orbitDeck(p,l,f)===orbitDeck(p,k,f))!==eq)throw Error("direct orbit census");
}
console.log("12 direct orbit controls");
function sig3(p,l){
 const existing=new Uint8Array(p);for(let i=1;i<p;i++)existing[i*i%p]=1;
 const X=Array.from({length:p},(_,i)=>i).filter(x=>x!==0&&x!==1&&x!==l);
 const ar=(x,y)=>existing[(y-x+p)%p];
 const rot=x=>((x<<1)|(x>>2))&7;
 const A=X.map(x=>ar(0,x)+2*ar(1,x)+4*ar(l,x));
 const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],T=new Uint16Array(4096);
 function eb(k,i,j){return i>j?1-eb(k,j,i):(k>>(i===0?j-1:2))&1;}
 for(let code=0;code<4096;code++){
  const m=[(code>>3)&7,(code>>6)&7,code>>9],k=code&7;
  let v=4096;
  for(const [i,j,h] of P){
   let a=m[i],b=m[j],c=m[h],z=eb(k,i,j)+2*eb(k,i,h)+4*eb(k,j,h);
   for(let r=0;r<3;r++,a=rot(a),b=rot(b),c=rot(c))v=Math.min(v,z+8*a+64*b+512*c);
  }
  T[code]=v;
 }
 const out=new Uint32Array(4096);
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)for(let k=j+1;k<X.length;k++){
  const code=ar(X[i],X[j])+2*ar(X[i],X[k])+4*ar(X[j],X[k])+8*A[i]+64*A[j]+512*A[k];
  out[T[code]]++;
 }
 return {out,T};
}
function inspect3(t){
 const A=Array.from({length:6},()=>Array(6).fill(0));
 for(let i=0;i<3;i++)A[i][(i+1)%3]=1;
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){A[j][i+3]=(t>>(3+3*i+j))&1;A[i+3][j]=1-A[j][i+3];}
 for(const [b,i,j] of [[0,3,4],[1,3,5],[2,4,5]]){A[i][j]=(t>>b)&1;A[j][i]=1-A[i][j];}
 for(let m=1;m<63;m++){
  const inSet=Array.from({length:6},(_,i)=>i).filter(i=>m>>i&1);
  const outSet=Array.from({length:6},(_,i)=>i).filter(i=>!(m>>i&1));
  if(inSet.length>1&&outSet.every(i=>inSet.every(j=>A[i][j]===A[i][inSet[0]])))return false;
  if(outSet.every(i=>inSet.every(j=>A[i][j]===1)))return false;
 }
 return true;
}
function fold3(t,T){
 const flip=b=>7^((b&1)|((b&2)<<1)|((b&4)>>1));
 return T[(7^(t&7))+8*flip((t>>3)&7)+64*flip((t>>6)&7)+512*flip(t>>9)];
}
for(const [p,l,k] of [[163,5,7],[239,13,114]]){
 const {out:a,T}=sig3(p,l),{out:b}=sig3(p,k);
 const dir=[],fold=[];
 for(let i=0;i<a.length;i++)if(a[i]!==b[i]&&inspect3(i)){
  dir.push([i,a[i],b[i]]);let j=fold3(i,T);
  if(j===i)fold.push([i,j,a[i],b[i]]);
  if(j!==i&&a[i]+a[j]!==b[i]+b[j])fold.push([i,j,a[i]+a[j],b[i]+b[j]]);
 }
 const want=p===163?[[10,3291,3299],[10,2042,5958,5970]]:[[10,8712,8728],[10,2042,19050,19098]];
 if(JSON.stringify([dir[0],fold[0]])!==JSON.stringify(want))throw Error("three-attachment witness");
 console.log({p,directed:dir[0],folded:fold[0]});
}
```
