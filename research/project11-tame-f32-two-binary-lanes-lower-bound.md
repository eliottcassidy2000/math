# A tame F32 obstruction beyond the two-point certificate

For two binary target lanes inside F32², impose invariance under simultaneous squaring on the full target point register. **No nonlinear retraction has all target reads of total degree ≤29.** Separate coordinate traces have degree 32, so the optimal strict source cutoff lies in {31,32,33}. The [two-point parity certificate over F8](https://github.com/eliottcassidy2000/math/blob/f6ce43ab64adba39a96c2f08cb3871e7655b53cb/research/hadamard-tame-f8-two-off-target-point-certificate.md) does not persist unchanged: at degree 26 and above no set of at most three off-corner points reproduces the corner XOR on the allowed space. The lower bound here instead uses an exhaustive code certificate with a linear solve for the second output bit, not a partition search over 1,024 points.

## Full four-fiber reads reduce to one product

Let F,G be the two binary outputs, pinned to the first and second coordinates on the four binary corners respectively. Their four fiber indicators are 1+F+G+FG, F+FG, G+FG and FG. Thus the full register has degree ≤D if and only if F,G,FG all belong to the allowed invariant binary space V_D.

Identify F32 with F₂[t]/(t⁵+t²+1). Reduced monomials are indexed by pairs in {0,…,31}². Simultaneous squaring rotates each positive index by doubling modulo 31 (with 31 representing a positive multiple of 31), fixing zero. For binary-valued invariant functions, coefficients are fixed by squaring, hence binary, and constant on each such orbit. Conversely each orbit sum is invariant and binary-valued. The allowed degrees therefore give exactly the span of orbit sums whose whole orbit is below D. There are 27 allowed orbits at D=29, giving 2²³ possible first bits F after the four independent pins.

The proof replay builds evaluation rows for that basis, with a row regarded as a bit vector of length 27. Rows that are identical can safely be identified. Gaussian elimination chooses independent evaluation rows P_j; for any row v, it records the unique expansion v=Σ m_j P_j. Given F, the condition FG∈V_D then imposes on the unknown G precisely

    F(v) · G(v) = Σ m_j F(P_j) · G(P_j).

This is linear in G. The independent rows already determine the coefficients of the putative product; the remaining equations enforce its values everywhere. Adding the four pins for G gives a necessary and sufficient linear test. All 8,388,608 pinned first bits give an inconsistent system. Separate traces have degree 16 each and their product has degree 32, giving the upper cutoff 33. Degrees 30 and 31 remain undecided here. This is the same observation-versus-full-gluing distinction as in the [atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): checking the two readable bits without their product does not certify the full register.

## Replay

The following is exact, uses 32-bit integer bit masks for the 27-dimensional function space, and can take a few minutes. A smaller control test at D=26 rejects all 32,768 first bits. The degree-29 assertion below was also run in full.

```js
function data(m,mod,D=(1<<m)-1){
 const q=1<<m,L=q-1;
 let e=Array(2*L),logs=Array(q).fill(-1);let x=1;for(let i=0;i<L;i++){if(logs[x]>=0)throw Error("not primitive");e[i]=e[i+L]=x;logs[x]=i;x<<=1;if(x&q)x^=mod;}
 const mul=(a,b)=>a&&b?e[logs[a]+logs[b]]:0;
 const pw=(a,i)=>i===0?1:a===0?0:e[(logs[a]*i)%L];
 const sh=j=>j===0?0:1+((2*j-1)%L),seen=new Set(),O=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  if(seen.has(a*q+b))continue;
  let Z=[],u=a,v=b;while(!seen.has(u*q+v)){seen.add(u*q+v);Z.push([u,v]);[u,v]=[sh(u),sh(v)];}
  if(Z.every(([u,v])=>u+v<=D))O.push(Z);
 }

 const sg=(x,y)=>{
  let a=0;for(let j=0;j<O.length;j++){let z=0;for(const [u,v] of O[j])z^=mul(pw(x,u),pw(y,v));if(z>1)throw Error("orbit trace");if(z)a|=1<<j;}return a;
 };
 if(O.length>=30)throw Error("wide");
 const V=[sg(0,0),sg(0,1),sg(1,0),sg(1,1)];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(a>1||b>1)V.push(sg(a,b));
 return {O,V:[...new Set(V)]};
}
const par=(x)=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};
function solve(D){
 const {O,V}=data(5,37,D),d=O.length,u=1<<d,M=u-1;
 let X=V.slice(0,4);
 const R=Array(d).fill(0), E=Array(d).fill(0), P=[],rows=[];
 for(let v of V){let w=v,m=0;while(w){let t=31-Math.clz32(w);if(R[t]){w^=R[t];m^=E[t];}else{R[t]=w;E[t]=m^(1<<P.length);m=1<<P.length;P.push(v);w=0;break;}}rows.push([v,m]);}
 if(P.length!==d)throw Error("rank");
 const pivot=Array(d).fill(0);let free=0;
 if(new Set(X).size!==4)throw Error("corner separation");
 for(let v of X)for(let w=v|(v===X[2]||v===X[3]?u:0);w&M;){let t=31-Math.clz32(w&M);if(pivot[t])w^=pivot[t];else{pivot[t]=w;break;}}
 const unwind=(a,P)=>{for(let i=0;i<d;i++)if(P[i]&&par(a&(P[i]&M))!==+(P[i]>=u))a^=1<<i;return a;};
 const base=unwind(0,pivot),dirs=[];for(let j=0;j<d;j++)if(!pivot[j])dirs.push(base^unwind(1<<j,pivot));
 let tested=0;
 for(let k=0;k<(1<<dirs.length);k++){
  let F=base;for(let i=0;i<dirs.length;i++)if(k>>i&1)F^=dirs[i];
  tested++;
  let J=0;for(let j=0;j<d;j++)if(par(F&P[j]))J|=1<<j;
  const Q=Array(d).fill(0);let ok=true;
  function add(w){while(w&M){let j=31-Math.clz32(w&M);if(Q[j])w^=Q[j];else{Q[j]=w;return true;}}return w===0}
  for(let j=0;j<4;j++)if(!add(X[j]|(j%2?u:0)))throw Error("pins");
  for(const [v,m] of rows){
   let b=m&J,w=par(F&v)?v:0;while(b){let j=31-Math.clz32(b&-b);w^=P[j];b&=b-1;}
   if(!add(w)){ok=false;break;}
  }
  if(ok){const G=unwind(0,Q);return {D,d,tested,F:O.filter((_,i)=>F>>i&1).map(o=>o[0]),G:O.filter((_,i)=>G>>i&1).map(o=>o[0])}}
 }
 return {D,d,tested};
}
const r=solve(29);
if(r.d!==27||r.tested!==8388608||r.F)throw Error("unexpected degree-29 solution or incomplete census");
```

For the small-witness comparison, take the XOR of the four binary-corner evaluation rows and search sums of at most three distinct off-corner signatures. At D=25 the pair with coordinate labels (2,8),(2,10) works (labels are binary polynomial coefficients in t). At D=26 the span has 19 basis rows and 204 distinct off-corner signatures; none of their singletons, pairs or triples matches the corner XOR. Invariance under adding further allowed monomials means a witness unavailable at D=26 cannot reappear at higher caps. This limited negative certificate is not used for the degree-29 proof.
