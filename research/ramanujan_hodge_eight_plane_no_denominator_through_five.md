# The eight-plane target has no certificate denominator of degree at most five

This is a degree obstruction for the exact [eight-plane target](https://github.com/hodge-computer/sextics/blob/main/data/eight-plane-configuration/instance.rec), not an existence or nonexistence result without a degree bound. It uses the [protected contract](https://github.com/hodge-computer/sextics/blob/main/formal/README.md), where q=1, A=X0³Y0³, and D must be relatively prime to F. In particular the result covers all complex denominators, including non-strict certificates and ones with no symmetry or pencil restriction.

## First cut: force the denominator into the Jacobian ideal

Set G_i=∂_iF and J=(G_i). Mod F, the cleared equation implies DA−Σ N_iG_i=0, since D is coprime to F. Euler gives F∈J. For D of degree k, multiplication by A from the ambient degree-k space to the degree-(k+6) Jacobian quotient was checked using the exact target modulo 101. Ranks of the Jacobian columns and of the columns with all degree-k multiples of A adjoined are:

| k | rank J | rank augmented | ambient D dimension | kernel dimension over C |
|---:|---:|---:|---:|---:|
| 4 | 1497 | 1623 | 126 | 0 |
| 5 | 2682 | 2928 | 252 | 6 |
| 6 | 4437 | 4863 | 462 | 36 |

For clarity, these are characteristic-zero conclusions, not an assumption that modular rank is always preserved. Smoothness makes the six gradients a regular sequence over C. The Koszul dimensions at degrees 10, 11 and 12 then give the displayed ranks of J exactly; the modular augmented rank is a lower bound over C. The kernel always contains J_k, of respective dimensions 0,6,36, so every bound here is sharp. Degrees below four are excluded by multiplying a putative DA∈J by a monomial to reach degree four. At degree five every surviving D is therefore D=c·G for a scalar vector c. At degree six every survivor is a sum of linear multiples of gradients; no exclusion at degree six is claimed.

## Second cut: exclude *all* degree-five gradient directions jointly

Put L_c=Σ c_i∂_i. If D=L_c F, one solution of the first contraction equation is N=A c. Every other numerator satisfying that equation modulo F differs from A c by a homogeneous radial numerator plus ΩG, where Ω is a skew matrix of linear forms. Indeed Euler removes the F multiple, and the remaining first syzygies are the Koszul ones. The radial numerator contributes exactly zero to the cleared q=1 equation, even before reducing a quotient.

Let M_D(V)=D div(V)−V·∇D. For a tangent numerator V=ΩG, the condition after dividing E by F is
```
T(c) + M_D(ΩG) = 0 mod F,
T(c)=D L_c A − A L_c D.
```
Enlarge the allowable repair space to the span of the 540 columns M_{G_l}(Ω_lG), letting the six skew matrices Ω_l vary independently among all linear ones, and add the 126 multiples F times degree-four monomials. This only makes a certificate easier. Then adjoin **all 21 coefficients** of T(c) as a quadratic polynomial in the six c_i. Their images are linearly independent modulo the enlarged repair space.

Here is the rank argument that makes this simultaneous over *all* directions in C^6. The enlarged repair matrix has rank at most 510 in characteristic zero, by two universal, disjoint subspaces of relations in the 540 input slots:

- **120 alternating relations.** Take Ω_(l i j) fully alternating in l,i,j, with arbitrary linear coefficients in the six variables. In Σ_l M_{G_l}(Ω_lG), the vector Σ_l G_l Ω_lG vanishes by antisymmetry, so its divergence is zero. Expanding that divergence reduces the sum to −2Σ_(l,i,j) F_(li) Ω_(l i j) G_j, also zero by symmetry of the Hessian in l,i. This supplies 6 times binom(6,3) relations.
- **36 radial relations modulo F.** Independently for each l, choose a constant vector b_l and set Ω_l=x b_l^T−b_l x^T. Then Ω_lG=x(b_l·G)−6F b_l, and M_{G_l}(Ω_lG) is a multiple of F (the two non-F terms cancel by Euler for degree-five polynomials). These relations are disjoint from the alternating ones: the repeated index condition Ω_(l l j)=0 would force x_l b_(l j)−x_j b_(l l)=0 for every j≠l, hence b_l=0.

Thus 126+540−120−36=510 is an unconditional upper rank. The exact finite-field ranks modulo 101 are **510 without T and 531 with its 21 quadratic coefficients**. The two ranks and column-count bound prove all 21 target columns independent in the characteristic-zero quotient. If T(c) were in the repair space, every c_i c_j would vanish, including c_i². Therefore c=0, forbidden for a denominator. This excludes degree five without requiring c rational, enumerating projective directions, or assuming absence of cancellations between different gradients.

The first-cut degree-six kernel gives a concrete next target: replace c by a vector of six linear forms, keep their Koszul relations, and test the resulting second-order quotient. The constant-direction theorem here does not justify omitting those cross terms.

## Standalone replay

Save the official instance.rec, run this with Node.js as `node check.js instance.rec`. It parses all 236 target terms and computes ranks over F_101. Degree-six first-cut elimination may take substantially longer than the degree-five second-cut calculation on an interpreted runtime.

```js
const fs = require("node:fs");
const s = fs.readFileSync(process.argv[2],"utf8");
const first = (s,k,p)=>{
const vs=["X0","X1","X2","Y0","Y1","Y2"],F=s.split("\nF: ")[1].split("\nA: ")[0].replace(/\s/g,"").split("+");const inv=a=>{let b=1;for(let e=p-2;e;e>>=1,a=a*a%p)if(e&1)b=b*a%p;return b;};const IV=Array.from({length:p},(_,i)=>i?inv(i):0);
const bit=[1,16,256,4096,65536,1048576];const C=[];
for(const t of F){const i=t.search(/[XY]/),pref=t.slice(0,i).replace(/\*$/,""),tail=t.slice(i),den=+(tail.match(/\/(\d+)$/)?.[1]??1);if(den%p===0)throw p;const a=vs.map(v=>{let m=tail.match(new RegExp(v+"(?:\\*\\*(\\d+))?"));return m?+(m[1]??1):0;});if(a.reduce((x,y)=>x+y,0)!==6)throw t;C.push([+(pref||1)%p*IV[den%p]%p,a.reduce((s,x,i)=>s+x*bit[i],0),a]);}
function mon(deg){const A=[];function rec(j,d,v,h){if(j===5){A.push([v+d*bit[j],(h+d)%2]);return;}for(let x=0;x<=d;x++)rec(j+1,d-x,v+x*bit[j],h+(j>=3?x:0));}rec(0,deg,0,0);return A;}
const um=mon(k+1),dm=mon(k),grad=bit.map((b,i)=>C.filter(([c,v,a])=>a[i]&&c).map(([c,v,a])=>[c*a[i]%p,v-b]));const out=[];
for(let parity=0;parity<2;parity++){const E=mon(k+6).filter(e=>e[1]===parity),n=E.length,map=new Map(E.map(([v],i)=>[v,i])),B=Array(n),v=new Uint8Array(n);let rank=0;
function add(m,row){v.fill(0);for(const [c,w] of row)v[map.get(w+m)]=c;
for(let i=0;i<n;i++){const a=v[i];if(a===0)continue;const pivot=B[i];if(!pivot){let z=IV[a];for(let j=i;j<n;j++)v[j]=v[j]*z%p;B[i]=v.slice();rank++;return;}for(let j=i+1;j<n;j++)if(pivot[j])v[j]=(v[j]+p*p-a*pivot[j])%p;}}
for(let i=0;i<6;i++)for(const [m,o] of um)if((o+(i>=3?1:0))%2===parity)add(m,grad[i]);const jr=rank,num=dm.filter(x=>1-x[1]===parity);for(const [m] of num)add(m,[[1,3*bit[0]+3*bit[3]]]);out.push({parity,rows:n,jr,ar:rank,d:num.length});}return out;
};
const second = (s,p)=>{
const vs=["X0","X1","X2","Y0","Y1","Y2"],bit=vs.map((_,i)=>16**i),IV=Array(p).fill(0);IV[1]=1;for(let i=2;i<p;i++)IV[i]=(p-(Math.floor(p/i)*IV[p%i])%p)%p;
const mod=x=>((x%p)+p)%p;
const F=new Map(),A=new Map([[3*(bit[0]+bit[3]),1]]);
for(const t of s.split("\nF: ")[1].split("\nA: ")[0].replace(/\s/g,"").split("+")){
const i=t.search(/[XY]/),c=+(t.slice(0,i).replace(/\*$/,"")||1),tail=t.slice(i),d=+(tail.match(/\/(\d+)$/)?.[1]??1);if(!IV[d%p])throw d;const e=vs.map(v=>{let m=tail.match(new RegExp(v+"(?:\\*\\*(\\d+))?"));return m?+(m[1]??1):0;});if(e.reduce((x,y)=>x+y,0)!==6)throw t;F.set(e.reduce((n,x,i)=>n+x*bit[i],0),mod(c*IV[d%p]));}
const add=(P,Q,a=1,shift=0)=>{for(const [u,b]of Q)P.set(u+shift,mod((P.get(u+shift)??0)+a*b));return P;};
const mul=(P,Q)=>{const M=new Map();for(const [u,b]of P)if(b)add(M,Q,b,u);return M;};
const der=(P,i)=>{let M=new Map;for(const [u,c]of P){let k=(Math.floor(u/bit[i]))%16;if(k&&c)M.set(u-bit[i],mod(k*c));}return M;};
const rows=d=>{const m=[];function rec(i,L,v){if(i===5){m.push(v+L*bit[i]);return;}for(let j=0;j<=L;j++)rec(i+1,L-j,v+j*bit[i]);}rec(0,d,0);return m;};
const E=rows(10),mb=rows(4),map=new Map(E.map((e,i)=>[e,i])),G=bit.map((_,i)=>der(F,i)),ii=vs.map((_,i)=>i),ret=[];

const n=E.length,base=Array(n).fill(null),v=new Uint8Array(n);let rank=0;
function col(P,shift=0){v.fill(0);for(const [u,k]of P)if(k)v[map.get(u+shift)]=k;for(let i=0;i<n;i++){let z=v[i];if(!z)continue;let R=base[i];if(!R){let b=IV[z];for(let j=i;j<n;j++)v[j]=v[j]*b%p;base[i]=v.slice();rank++;return;}for(let j=i+1;j<n;j++)if(R[j])v[j]=(v[j]+p*p-z*R[j])%p;}}
for(const m of mb)col(F,m);
for(let l=0;l<6;l++){
const D=G[l],DH=ii.map(i=>der(D,i)),DF=G.map(g=>mul(D,g));
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){const cross=add(mul(DH[j],G[i]),mul(DH[i],G[j]),-1);for(let k=0;k<6;k++){const X=add(new Map(),cross,1,bit[k]);if(k===i)add(X,DF[j]);if(k===j)add(X,DF[i],-1);col(X);}}
}
const r=rank;
for(let i=0;i<6;i++)for(let j=i;j<6;j++){const T=add(mul(G[i],der(A,j)),mul(A,der(G[i],j)),i===j?-1:-2);if(i!==j)add(T,mul(G[j],der(A,i)));col(T);}
return [r,rank];};
for (const k of [4,5,6]) console.log(k, first(s,k,101));
const ans=second(s,101);
if(ans[0]!==510||ans[1]!==531) throw Error("unexpected second-cut ranks");
console.log(ans);
```

Independent cross-checks of the second-cut operator used each of the six coordinate gradients and their sum separately: the coefficient matrix had rank 210 and the single target raised it to 211 in all seven. The joint rank certificate above is stronger than those pointwise checks.
