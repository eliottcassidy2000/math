# Mixed marked wraps invisible to every one-parameter return

**Proved.** In a finite binomial chart with several marked coefficient parameters, the pure axis orders of the one-parameter theorem no longer suffice. The coefficient monomial ideals before and after forgetting each spatial mark do suffice. Moreover, a nonzero coefficient monomial can vanish under **every** one-parameter truncated arc. The exact invisible locus is the Newton polyhedron of the coefficient ideal.

For a rectangular coefficient truncation, the minimum number of parameters needed by a monomial probe is an exact bin-packing number. In characteristic p there are examples requiring arbitrarily many parameters even when arbitrary polynomial probes into rectangular truncations are permitted. These are finite marked return-chart statements, not descent or an absolute shtuka.

## 1. The mixed ideal replaces the one-axis annihilation order

Let the original chart have the marked presentation

    B = K[t₁,…,t_d,Y₁,…,Y_r] /
        (I, Y_i^{N_i} − m_i, Y_i^{k_i} for all i),

where I is a proper zero-dimensional monomial ideal supported at the origin; each m_i is a positive-degree coefficient monomial or zero. The coefficients of nonzero monomials in the displayed relations are one. Extend [Euclid's axis reconstruction](https://github.com/eliottcassidy2000/math/commit/0e048c52318752f8e6a8f81fb98c8acf3812474f) by reading the **coefficient kernel ideals**

    J    = ker(K[t] → B),
    J_i  = ker(K[t] → B/(Y_i)),

and by retaining d_i=ord(Y_i mod all t's) and h_i=ord_B(Y_i).

Before the spatial cutoffs, the monic relations give a free K[t]/I basis of all Y-residues w_i<N_i. In residue w, cutting Y_i^{k_i} adds the coefficient relation m_i raised to max(0, ceil((k_i−w_i)/N_i)); exponent zero kills the entire residue. The residue-zero summand gives J, since it is the summand containing the coefficient image. Setting Y_i=0 gives

    J_i = J + (m_i).

Indeed the remaining spatial relations add exactly their previous residue-zero coefficient relations, while the old relation m_i^{ceil(k_i/N_i)} is redundant modulo (m_i). If m_i survives modulo J, necessarily k_i>N_i (otherwise Y_i^{N_i}=0, hence so is m_i), and d_i=N_i. The unique componentwise-minimal coefficient monomial killed in J_i but not in J is exactly m_i. If J_i=J there is no surviving wrap and Y_i^{d_i}=0. Therefore the canonical marked presentation is J together with Y_i^{h_i}=0 and Y_i^{d_i}=the inferred monomial or zero. These relations hold in the original ring; conversely they imply I, the original cutoffs, and the original wraps. The original presentation is recovered up to marked isomorphism, not the invisible presentation parameters themselves.

An executable mixed read is to compare rank([multiplication by t^a, multiplication by Y_i]) with rank(multiplication by Y_i). Equality tests t^a in J_i. Pure powers alone need not see the minimum. This complements [the marked power-image obstruction](https://github.com/eliottcassidy2000/math/commit/688259a91cfdb4c64ecdef93b4beabe498388ed6) and [Hadamard's trace registry](https://github.com/eliottcassidy2000/math/commit/b61d2ec823a55174a23e53e85073a410aa769917): recovering the ring with its marks does not recover arrows between different rings.

## 2. All one-parameter probes can agree on different ordered marks

A one-parameter truncated probe is any K-algebra map K[t]/J → K[u]/(u^b), with arbitrary b≥1 and arbitrary images for the marked coefficient generators. Write NP(J) for the convex hull of the exponents of the monomials in J, closed upwards. For a surviving coefficient monomial t^a, **some** one-parameter probe retains it iff a lies outside NP(J).

If a probe retains it, let v_i be the order of the leading nonzero term of the image of t_i. These orders are positive. For a t_i mapped to zero, necessarily a_i=0; give it a sufficiently large finite order in the following inequalities. Each generator t^g of J gives v·g≥b. On the other hand v·a<b: leading orders add exactly for a product that survives in K[u]/(u^b). These inequalities separate a from NP(J). Conversely, strict separation from an upward rational polyhedron can be chosen with strictly positive rational weights (perturb a nonnegative separator), then scaled to integers. Choose b=min_g v·g and map t_i to u^{v_i}; every generating monomial of J vanishes but t^a survives. This is also the elementary truncated-arc form of the [monomial integral-closure / Newton-polyhedron criterion](https://arxiv.org/abs/2409.07986). Applied to the chart, a surviving coefficient remains nonzero after this base change: the coefficient module K[t]/J is a direct summand, indexed by residue zero.

For the rectangular coefficient ring with truncations t_i^{L_i}=0, the exact test simplifies to

    Σ a_i/L_i < 1.

For example take R=K[x,z]/(x³,z³). The distinct ordered marked charts with Y^N=x²z and Y^N=xz², with Y^{2N}=0 in both, have the same separate axis orders: x and z have order 3, both retain order 3 modulo Y, and Y has order 2N (order N after killing either coefficient parameter). Both mixed wraps have Σ a_i/L_i=1, so **all** one-parameter base changes agree, including nonmonomial substitutions. But x²z lies in (Y) in the first chart and not the second, and the opposite holds for xz². The unmarked charts can be exchanged by swapping x,z; the ordered marks are precisely what this comparison must keep.

## 3. Exact parameter cost for a monomial probe

For a box source, allow a probe into a box K[u₁,…,u_m]/(u_j^{B_j}) by monomial substitutions for the t_i. Ignore indices with a_i=0 (send those t_i to zero). The least m retaining t^a is the minimum number of bins for the weights a_i/L_i, with **strict** capacity one in each bin.

Necessity: any nonzero monomial image t_i↦∏u_j^{v_ij} must have a witness j with L_i v_ij≥B_j for its required nilpotence. Assign i to one such witness. In each output parameter, survival of the read requires Σ_i a_i v_ij<B_j, so the assigned weights sum to less than one. Sufficiency: pick B_j divisible by all L_i assigned to that bin and use t_i↦u_j^{B_j/L_i}. This makes all required powers vanish and the read survives.

There is also an exact case for **arbitrary** substitutions. In characteristic p, take r marked parameters with t_i^p=0 and ask to retain t₁⋯t_r. Its minimum number of box parameters is ⌈r/(p−1)⌉. Frobenius says every monomial in an image f_i with f_i^p=0 has at least one witness j with exponent at least B_j/p: p-th powers of distinct surviving monomials cannot cancel. A monomial term from ∏f_i can survive only if at most p−1 chosen witnesses land in any one of the output parameters. Therefore r≤m(p−1). Conversely use u_j^p=0 and send up to p−1 of the t_i to each u_j. For example the three- to five-mark transition costs 3→5 parameters in characteristic two but 2→3 in characteristic three. This is a finite prime-palette distinction; it does not identify the characteristic-two carrier with the characteristic-three one, or glue the actual level-11 Hodge and Frobenius lines.

## Archive draws

- [The weighted Newton polygon for moved tournament modules](https://github.com/eliottcassidy2000/math/commit/e6926ed81c3a442c463b0f0a62ae85da5a754bfe) retains supporting slopes without claiming that they recover every deck coefficient. Here supporting slopes characterize exactly the failure of one-parameter reads, not the marked ring itself.
- [The resonant runner atlas](https://github.com/eliottcassidy2000/math/commit/4668613285cad2d389ae74dbf17b36ba87e9d679) distinguishes a one-dimensional geodesic from its ambient torus. The truncated-arc blindness here is a proved algebraic analogue of that distinction, not a result on LRC(14).
- [A fixed marked Keller collision trace](https://github.com/eliottcassidy2000/math/commit/c59923f3d39dde1f276b8a07f1bc9973b83b8e7c) holds its target fixed before changing the prime. Here fixing the ordered monomial marks is what makes the obstruction visible despite complete agreement after one-parameter base changes.

## Replay

The independent monomial-action replay reconstructs 550 mixed charts and compares 124,344 marked generator actions. It also checks 200,052 literal polynomial-arc products over F₂, 196 box exponents, 4,900 nonbox Newton tests, and 426 monomial-packing feasibility cases.

```js
function *box(N,i=0,a=[]){if(i===N.length){yield a.slice();return;}for(let j=0;j<N[i];j++){a[i]=j;yield*box(N,i+1,a);}}
const le=(a,b)=>a.every((x,i)=>x<=b[i]),key=a=>String(a);
function killed(G,a){return G.some(g=>le(g,a));}
function scl(n,a){return a.map(x=>n*x);}
function cut(C,w){
 const G=C.G.slice();
 for(let i=0;i<w.length;i++){
  let r=Math.ceil((C.k[i]-w[i])/C.N[i]);if(r<=0)return [[0,0]];
  if(C.s[i])G.push(scl(r,C.s[i]));
 }
 return G;
}
function basis(C){return [...box(C.N)].flatMap(w=>[...box(C.L)].filter(a=>!killed(cut(C,w),a)).map(a=>[...a,...w]));}
function mul(C,z,i,h=1){
 let a=z.slice(0,2),w=z.slice(2);
 if(i<2)a[i]+=h;
 else {let j=i-2;w[j]+=h;let q=Math.floor(w[j]/C.N[j]);w[j]%=C.N[j];
  if(q&&!C.s[j])return null;if(q)a=a.map((v,l)=>v+q*C.s[j][l]);}
 return killed(cut(C,w),a)?null:[...a,...w];
}
function rebuild(C){
 const B=basis(C),Z=Array(2+C.N.length).fill(0);
 const J=[...box(C.L)].filter(a=>killed(cut(C,C.N.map(()=>0)),a));
 const G=C.L.map((x,i)=>C.L.map((_,j)=>i===j?x:0)).concat(J);
 const s=[],N=[],k=[];
 for(let i=2;i<Z.length;i++){
  let h=1,d=0;while(true){const z=mul(C,Z,i,h);if(!d&&(!z||z[0]+z[1]>0))d=h;if(!z)break;h++;}
  const Yi=new Set(B.map(z=>mul(C,z,i)).filter(Boolean).map(key));
  const extra=[...box(C.L)].filter(a=>!killed(G,a)&&Yi.has(key([...a,...C.N.map(()=>0)])));
  const min=extra.filter(a=>!extra.some(b=>key(a)!==key(b)&&le(b,a)));
  if(min.length>1)throw Error('extra generator');s.push(min[0]||null);N.push(d);k.push(h);
 }
 const D={L:C.L,G,s,N,k},F=basis(D),seen=new Set();
 if(F.length!==B.length)throw Error('dimension');
 function map(z){let y=Z;for(let i=0;i<z.length&&y;i++)if(z[i])y=mul(C,y,i,z[i]);return y;}
 for(const z of F){const y=map(z);if(!y||seen.has(key(y)))throw Error('basis');seen.add(key(y));
  for(let i=0;i<z.length;i++){const u=mul(D,z,i),v=mul(C,y,i);if(key(u&&map(u))!==key(v))throw Error('mul');}}
 return F.length*(2+C.N.length);
}
function polyMul(a,b,n){let c=0;for(let j=0;j<n;j++)if((b>>j)&1)c^=a<<j;return c&((1<<n)-1);}
function pow(a,k,n){let z=1;for(let i=0;i<k;i++)z=polyMul(z,a,n);return z;}
let seed=1;const rng=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
let actions=0,arcs=0,arcMonomials=0,packChecks=0,nonboxes=0;
for(let q=0;q<550;q++){
 const r=1+rng(3),L=[2+rng(4),2+rng(4)],G=[[L[0],0],[0,L[1]]];
 if(q%2)G.push([1+rng(L[0]-1),1+rng(L[1]-1)]);
 const N=Array.from({length:r},()=>1+rng(4)),k=N.map(n=>1+rng(3*n)),s=N.map(()=>rng(4)?[1+rng(3),rng(4)]:null);
 actions+=rebuild({r,L,G,N,k,s});
}
for(let X=2;X<=5;X++)for(let Y=2;Y<=5;Y++){
 for(let n=1;n<=7;n++){
  const ax=[...Array(2**(n-1)).keys()].map(j=>2*j).filter(a=>pow(a,X,n)===0);
  const ay=[...Array(2**(n-1)).keys()].map(j=>2*j).filter(a=>pow(a,Y,n)===0);
  for(const a of ax)for(const b of ay)for(let i=0;i<X;i++)for(let j=0;j<Y;j++){
   const prod=polyMul(pow(a,i,n),pow(b,j,n),n);
   if(prod&&(i*Y+j*X>=X*Y))throw Error('arc invisible');arcs++;
  }
 }
 for(let i=0;i<X;i++)for(let j=0;j<Y;j++){
  const n=X*Y,ok=i*Y+j*X<n,got=[...box([n+1,n+1])].some(([v,w])=>v>0&&w>0&&X*v>=n&&Y*w>=n&&i*v+j*w<n);
  if(ok!==got)throw Error('arc exact');arcMonomials++;
 }
}
function pack(a,L,bins){
 const v=Array(bins).fill(0);
 function r(i){if(i===a.length)return true;for(let j=0;j<bins;j++){const q=a[i]*6/L[i];if(v[j]+q>=6)continue;
  v[j]+=q;if(r(i+1))return true;v[j]-=q;}return false;}
 return r(0);
}
function mono(a,L,bins){
 const b=[...box(Array(bins).fill(6))],v=Array(bins).fill(0),q=L.map(l=>b.filter(w=>w.some(x=>l*x>=6)));
 function r(i){if(i===a.length)return true;
  for(const w of q[i])if(w.every((x,j)=>v[j]+a[i]*x<6)){
   w.forEach((x,j)=>v[j]+=a[i]*x);if(r(i+1))return true;w.forEach((x,j)=>v[j]-=a[i]*x);
  }return false;}
 return r(0);
}
for(let d=1;d<=4;d++)for(const L0 of box(Array(d).fill(2))){
 const L=L0.map(x=>x+2);
 for(const a0 of box(L.map(x=>x-1)))for(let b=1;b<=d;b++){
  const a=a0.map(x=>x+1);
  if(pack(a,L,b)!==mono(a,L,b))throw Error('bin packing');packChecks++;
 }
}
function underSegment(a,g,h){
 let lo=[0,1],hi=[1,1];
 const gt=(x,y)=>x[0]*y[1]>y[0]*x[1];
 for(let j=0;j<2;j++){
  const A=h[j]-g[j],B=a[j]-g[j];
  if(!A&&B<0)return false;
  if(A>0&&gt(hi,[B,A]))hi=[B,A];
  if(A<0&&gt([-B,-A],lo))lo=[-B,-A];
 }
 return !gt(lo,hi);
}
for(let X=2;X<=6;X++)for(let Y=2;Y<=6;Y++)for(let i=1;i<X;i++)for(let j=1;j<Y;j++){
 const G=[[X,0],[i,j],[0,Y]];
 for(const a of box([X,Y])){
  const contained=G.some(g=>G.some(h=>underSegment(a,g,h)));
  const separates=[...box([8,8])].some(([v,w])=>v>0&&w>0&&a[0]*v+a[1]*w<Math.min(...G.map(g=>g[0]*v+g[1]*w)));
  if(separates===contained)throw Error('Newton hull');nonboxes++;
 }
}
console.log(JSON.stringify({charts:550,actions,arcs,arcMonomials,packChecks,nonboxes}));
```
