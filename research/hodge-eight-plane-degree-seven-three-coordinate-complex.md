# Eight-plane case: no three-coordinate polar denominator at degree seven over C

Extend the [two-coordinate exclusion and shared Jacobian tests](https://github.com/eliottcassidy2000/math/blob/d9ff65986407a30ff95f4ff22a796338ea86dad9/research/hodge-eight-plane-degree-seven-two-coordinate-polar.md). For the [fixed target](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), there is no certificate with D=Σ_(i∈I) a_i F_i + L F, |I|≤3, even for complex quadratics a_i and unrestricted certificate numerator. The denominator can meet the Jacobian condition, but cannot meet the Hessian condition. This does not exclude a denominator supported on four or more coordinates.

## Exact tests

For any three coordinate indices take the six quartic Hessian entries H=(F_ii,F_ij,F_ik,F_jj,F_jk,F_kk). The map sending six quartics to their dot product with H in (S/J)_8 has rank 741 of 756 mod 101. The 336-column Jacobian block has full rank. Therefore over C the entire kernel consists of tuples M H with M a constant skew 6×6 matrix: the 15 constant Koszul relations are independent because the six H entries are independent (even five independent entries could generate rank at most 630).

Separately, for each triple the common projective zero locus of H has dimension <2 over C. In fact it misses the fixed P³ given by z4=z0+2z1+3z2+4z3 and z5=2z0+3z1+5z2+7z3 in source coordinate order. Restrict H to this P³, multiply by all sextic monomials, and compute rank 286 of 286 in degree ten mod 101 for every triple. This full rank persists in characteristic zero and gives no common zero on the slice. Any closed projective locus of dimension ≥2 in P⁵ would meet that slice.

## Why the two tests rule out complex squares

Write a,b,c for the three quadratic coefficients, and U=(a²,2ab,2ac,b²,2bc,c²). By the shared degree-seven and degree-eight Jacobian tests, the certificate requires U·H∈J_8, so U=M H. Since H is linearly independent, the dimension of the span of the six components of U must be the rank of a skew matrix, hence even.

- If a,b,c span one dimension, the span of U has dimension one. If they span two, it has dimension three: for independent quadratics a,b, any constant quadratic relation on them factors over C and would make them proportional.
- If they span three, the rational map [a:b:c] has irreducible image not contained in a line. At most one independent conic can vanish on the image: two independent plane conics can share only a line component (or no curve component), whereas this image is irreducible and not linear. The span of U has dimension five or six. Evenness forces six.

In the last case M is invertible, so every H entry is a linear combination of products of a,b,c. Three quadrics in P⁵ have common zero locus of dimension at least two, by the projective dimension theorem. It would lie inside the H base locus, contradicting the slice computation. The all-zero w gives D=LF, disallowed by coprimality.

The proof needs no positivity or reality hypothesis. The same dimension test by itself stops at four coordinates: ten quartic coefficient slots already give 1260 columns even before considering the rank-one constraint.

## Exact replay

Use the protected instance.rec as argv[2]. Both blocks use it unchanged (all 236 monomials); the first asserts the exact rank of each triple map, the second the rank of each restricted ideal in degree ten.

```js
const raw=require('node:fs').readFileSync(process.argv[2],'utf8');
const emit=()=>{};
const triple=(raw,P,d)=>{
const m=raw.match(/^F: ([\s\S]*?)^A:\s*(.*)$/m), names=['X0','X1','X2','Y0','Y1','Y2'], pw=names.map((_,i)=>16**i), inv=new Int32Array(P);inv[1]=1;for(let i=2;i<P;i++)inv[i]=P-Math.floor(P/i)*inv[P%i]%P;
const lee=(s)=>s.trim().replace(/\s+/g,'').match(/[+-]?[^+-]+/g).map(u=>{let [t,b='1']=u.split('/'),a=1,ex=Array(6).fill(0),sg=1;if(t[0]==='-')sg=-1;t=t.replace(/^[+-]/,'');for(const f of t.split(/(?<!\*)\*(?!\*)/)){let [n,e='1']=f.split('**');if(names.includes(n))ex[names.indexOf(n)]=+e;else a=a*(Number(n)%P)%P;}if(Number(b)%P===0)throw Error('bad prime');return [ex.reduce((s,e,i)=>s+e*pw[i],0),(sg*a*inv[Number(b)%P]%P+P)%P,ex];});
const F=lee(m[1]),A=lee(m[2]);if(F.length!==236)throw Error(F.length);
const mon=(k)=>{let a=[];const f=(j,r,c)=>{if(j===5){a.push(c+r*pw[j]);return;}for(let i=0;i<=r;i++)f(j+1,r-i,c+i*pw[j]);};f(0,k,0);return a;};
const rows=mon(8), idx=new Map(rows.map((v,i)=>[v,i])), basis=Array(rows.length);let r=0;const push=(seed,shift)=>{const a=new Int32Array(rows.length);for(const [k,x] of seed)a[idx.get(k+shift)]=x;for(let i=0;i<a.length;i++)if(a[i]){const b=basis[i],s=(a[i]%P+P)%P;if(!s)continue;if(!b){const t=inv[s];for(let j=i;j<a.length;j++)if(a[j])a[j]=((a[j]%P+P)%P)*t%P;basis[i]=a;r++;return;}for(let j=i;j<a.length;j++)if(b[j])a[j]-=b[j]*s;}};
for(let i=0;i<6;i++){const df=F.filter(([k,x,e])=>e[i]&&x).map(([k,x,e])=>[k-pw[i],x*e[i]%P]);for(const t of mon(3))push(df,t);}
const J=r,base=basis.slice(), out=[];const diff=(i,j)=>F.filter(([k,x,e])=>e[i]&&e[j]>(i===j?1:0)&&x).map(([k,x,e])=>[k-pw[i]-pw[j],x*e[i]*(e[j]-(i===j?1:0))%P]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){for(let z=0;z<basis.length;z++)basis[z]=base[z];r=J;for(const [u,v] of [[i,i],[i,j],[i,k],[j,j],[j,k],[k,k]])for(const t of mon(4))push(diff(u,v),t);out.push([i,j,k,r-J]);emit(out.at(-1));}return {J,out};};
const slice=(raw,P,d)=>{const m=raw.match(/^F: ([\s\S]*?)^A:\s*(.*)$/m), names=['X0','X1','X2','Y0','Y1','Y2'], pw=names.map((_,i)=>16**i), inv=new Int32Array(P);inv[1]=1;for(let i=2;i<P;i++)inv[i]=P-Math.floor(P/i)*inv[P%i]%P;
const lee=(s)=>s.trim().replace(/\s+/g,'').match(/[+-]?[^+-]+/g).map(u=>{let [t,b='1']=u.split('/'),a=1,ex=Array(6).fill(0),sg=1;if(t[0]==='-')sg=-1;t=t.replace(/^[+-]/,'');for(const f of t.split(/(?<!\*)\*(?!\*)/)){let [n,e='1']=f.split('**');if(names.includes(n))ex[names.indexOf(n)]=+e;else a=a*(Number(n)%P)%P;}if(Number(b)%P===0)throw Error('bad prime');return [ex.reduce((s,e,i)=>s+e*pw[i],0),(sg*a*inv[Number(b)%P]%P+P)%P,ex];});
const F=lee(m[1]),A=lee(m[2]);if(F.length!==236)throw Error(F.length);
const mon=(k)=>{let a=[];const f=(j,r,c)=>{if(j===5){a.push(c+r*pw[j]);return;}for(let i=0;i<=r;i++)f(j+1,r-i,c+i*pw[j]);};f(0,k,0);return a;};

const enc=(a,j)=>a.reduce((s,c,i)=>s+c*16**i,0), B=[1,16,256,4096];
const li=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,2,3,4],[2,3,5,7]];
const mons=(k)=>{const a=[];for(let i=0;i<=k;i++)for(let j=0;j<=k-i;j++)for(let l=0;l<=k-i-j;l++)a.push(enc([i,j,l,k-i-j-l]));return a;};
const H={};for(let i=0;i<6;i++)for(let j=i;j<6;j++){const a=new Map();for(const [_,x,e] of F){const c=x*e[i]*(e[j]-(i===j))%P;if(!c)continue;let poly=new Map([[0,c]]);for(let z=0;z<6;z++)for(let n=0;n<e[z]-(z===i)-(z===j);n++){let q=new Map();for(const [k,v] of poly)for(let u=0;u<4;u++)if(li[z][u])q.set(k+B[u],((q.get(k+B[u])||0)+v*li[z][u])%P);poly=q;}for(const [k,v] of poly)a.set(k,((a.get(k)||0)+v)%P);}H[i+','+j]=[...a].filter(x=>x[1]);}
let out=[];const rows=mons(d),idx=new Map(rows.map((v,i)=>[v,i]));for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){const b=Array(rows.length);let r=0;for(const [u,v] of [[i,i],[i,j],[i,k],[j,j],[j,k],[k,k]])for(const t of mons(d-4)){const a=new Int32Array(rows.length);for(const [z,c] of H[u+','+v])a[idx.get(z+t)]=c;for(let l=0;l<a.length;l++){const x=(a[l]%P+P)%P;if(!x)continue;if(!b[l]){for(let h=l;h<a.length;h++)a[h]=((a[h]%P+P)%P)*inv[x]%P;b[l]=a;r++;break;}for(let h=l;h<a.length;h++)a[h]-=b[l][h]*x;}}out.push([i,j,k,r]);}return [rows.length,out];};
const T=triple(raw,101,0), [n,S]=slice(raw,101,10);
if(T.J!==336||T.out.length!==20||T.out.some(a=>a[3]!==741))throw Error(JSON.stringify(T));
if(n!==286||S.length!==20||S.some(a=>a[3]!==n))throw Error(JSON.stringify(S));
console.log({triples:T.out.length, hessianRank:T.out[0][3], sliceRank:n});
```
