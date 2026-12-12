# Pair readings reconstruct every coefficient of a simple spectral seam network

2026-12-12. [Cauchy's one-port sewing law](https://github.com/eliottcassidy2000/math/commit/ecee9d5d4b57a2b575f83bdbcdf5c2585a326da0) shows what single-edge data determines when every seam at a module uses the same physical vertex. For arbitrary multiple ports, there is a sharp local upgrade: single-seam and incident-pair readings determine the entire spectral pencil on a simple seam graph. Parallel seams can defeat even the full pair bank.

## Setup and reconstruction

Work over an even finite field. For a known simple graph G of modules, put an arbitrary symmetric matrix C_v in each disjoint module v. A marked edge e=uv connects a specified terminal in u to one in v. Different marked edges can use the same terminal in a module. Set the unmarked intermodule contacts to zero. Denote the independent squared contact colors by w_e. The characteristic polynomial P(w;t) is multiaffine in the w_e: a determinant cycle of length at least three cancels against its reverse, choosing the first such cycle by the least involved vertex; the surviving terms use disjoint transpositions.

Write c_S(t) for the coefficient of the product of w_e for e in S, b=c_empty, and c_e, c_ef for singleton and pair coefficients. The zero reading gives b; turn on one seam at color 1 to recover c_e, and two incident seams at color 1 to recover c_ef by subtracting the corresponding lower readings. No other measurements are required. In particular, the required number is at most

    1 + |E(G)| + sum_v binomial(deg(v),2),

not 2^|E(G)|. There is no restriction on cycles in the simple seam graph.

For each pair of seams incident to a common module (unique by simplicity), define the rational quantity

    k_ef = 1 + b c_ef/(c_e c_f).

Both denominators are nonzero polynomials because every singleton deletes one terminal in each of two modules, leaving a product of monic determinants. The exact reconstruction, with arithmetic in F_q(t), is

    c_S = b [product_(e in S) (c_e/b)] *
             product_v [sum_(M a matching on S_v) product_(ef in M) k_ef],

where S_v is the set of edges of S incident to v, and a matching here is a collection of disjoint unordered pairs of elements of S_v, including the empty collection. The divisions cancel in the resulting polynomial. A seam may participate in a pair at each of its two ends; the two local matchings need not form a matching of the entire line graph.

## Why only pairs survive

Put B_v=tI-C_v and R_v=B_v^(-1) over F_q(t). If the edges in S use distinct physical terminals, the determinant expansion stated above gives c_S as the product of the determinants of B_v with the chosen terminals deleted. Dividing by b, Jacobi's complementary-minor identity gives the product of principal minors of R_v at the chosen terminals. It follows directly from the block inverse and Schur complement, since the complementary principal block is invertible over F_q(t) by monicity. Repeating a terminal instead gives c_S=0; writing a minor with repeated rows and columns gives zero as well, so the formula remains valid if we index R_v by seam incidences.

At a module v let d_e be the nonzero diagonal entry of R_v at the port of e. The symmetric determinant for S_v has the same cancellation of reversed long cycles. Factoring out product d_e yields the local matching sum with pair weight (R_v[port e,port f])²/(d_e d_f). The singleton observations give the product of d_e across each seam. For an incident pair the quotient b c_ef/(c_e c_f) equals the normalized two-port determinant at its unique shared module, which is 1 plus that squared pair weight. This establishes the global formula.

In particular k_ef=1 identifies repeated terminals exactly: the two-port minor is zero for a repeated port and nonzero for distinct ports, because the corresponding complementary determinant is monic. When all seams share one port per module, any set with two incident edges has zero coefficient, and the surviving formula is Cauchy's one-port matching pencil. The present result reconstructs the whole pencil, not the internal matrices or the individually factored singleton responses.

## Every incident pair can carry its own information

In a module of seam-degree d give each incident edge a distinct two-vertex block, using the first of the two vertices for its terminal. Put C_v=X_v tensor J_2, where J_2 is the 2-by-2 all-ones matrix and X_v is arbitrary symmetric with zero diagonal. Then C_v²=0 since J_2²=0, and hence det(tI-C_v)=t^(2d) and R_v=t^(-1)I+t^(-2)C_v. Every terminal diagonal is t^(-1), while every local k_ef is x_ef²/t², independently set for each pair. Thus one can modify one incident pair without changing the zero reading, the single readings, or any other two-seam reading, at any tested values of the colors. Any universal scheme restricted to activating at most two seams at once must therefore probe every incident pair. This proves sharpness of the *pair part* of the bank, not a lower bound on measurements allowed to activate three or more seams.

## Why three parallel seams break the theorem

Use two modules of six vertices with three distinct ports each, as in the preceding construction, and join corresponding ports by three seams. In board A put x_12=x_13=1 in the left module and all other x's zero. In board B put x_12=1 on the left and x_13=1 on the right. Each edge pair has the same two-port product in both boards, so the zero, singleton and all pair coefficients agree. For all three ports, put g=t^(-2). The normalized local product is (1+g+g) times 1 in board A, but (1+g)^2 in board B. Since the baseline is t^12 and the product of its three singleton ratios is t^(-6), the triple coefficients differ by exactly t^2. Thus even obtaining *every* pair reading at every color does not rescue the parallel-seam case.

These are marked finite spectral charts. As in the [two-star cross-cut encoding](fermat_double_star_spectral_seam_factorization_20261212.md), the symmetric pencil is the half-characteristic pencil of an alternating two-bank contact matrix. This is not an unlabeled tournament invariant or an analytic absolute shtuka. The useful structural point is precise: in a simple network the local quadratic interactions determine the higher answers; locating two interactions on the same side of a parallel seam bundle or on opposite sides is extra information.

## Replay

The replay uses ordinary elimination at F16 evaluation points and subset differences to obtain literal coefficients. It tests the reconstruction on 9,270 evaluated coefficients, including 654 incident pairs using repeated terminals, and checks the independent knob at 240 parameter/evaluation pairs. For the explicit parallel counterexample all 16 points of F16 are checked, which proves polynomial equality or the given difference since the degree is at most twelve.

```js

const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&16)x^=19;}return z;};
const M=Array.from({length:16},(_,x)=>Array.from({length:16},(_,y)=>mul(x,y)));
const inv=M.map(row=>row.indexOf(1));
const check=(a,b,what)=>{if(a!==b)throw Error(what+": "+a+" != "+b);};
function det(C,t){
 const A=C.map((r,i)=>r.map((x,j)=>x^(i===j?t:0)));let z=1;
 for(let i=0;i<A.length;i++){
  let p=i;while(p<A.length&&!A[p][i])p++;if(p===A.length)return 0;
  [A[i],A[p]]=[A[p],A[i]];const a=A[i][i];z=M[z][a];
  for(let j=i+1;j<A.length;j++){const w=M[A[j][i]][inv[a]];
   for(let k=i+1;k<A.length;k++)A[j][k]^=M[w][A[i][k]];}
 }return z;
}
function coeff(C,E,t){
 const D=C.map(r=>r.slice()), out=[];
 for(let s=0;s<1<<E.length;s++){E.forEach(([i,j],k)=>{D[i][j]=D[j][i]=(s>>k)&1;});out[s]=det(D,t);}
 for(let i=0;i<E.length;i++)for(let s=0;s<out.length;s++)if(s>>i&1)out[s]^=out[s^(1<<i)];
 return out;
}
const zero=n=>Array.from({length:n},()=>Array(n).fill(0));
let seed=3912233, rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>13)%n;
let points=0, coefficients=0, collisions=0, sharedPhysical=0;
for(let trial=0;trial<360;trial++){
 const k=4,N=3*k,C=zero(N),E=[],profiles=[];
 for(let a=0;a<k;a++)for(let i=3*a;i<3*a+3;i++)for(let j=i;j<3*a+3;j++)C[i][j]=C[j][i]=rnd(trial%2?16:2);
 for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)if(trial%4===0||rnd(4)){
  E.push([3*a+rnd(3),3*b+rnd(3)]);profiles.push([a,b]);
 }
 const t=1+rnd(15),P=coeff(C,E,t);
 if(!P[0]||profiles.some((_,i)=>!P[1<<i])){collisions++;continue;}
 const W=Array.from({length:E.length},()=>Array(E.length).fill(0));
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
  const r=M[M[P[(1<<i)|(1<<j)]][P[0]]][inv[M[P[1<<i]][P[1<<j]]]];
  const meet=profiles[i].some(v=>profiles[j].includes(v));
  if(!meet)check(r,1,"disjoint seams");
  if(E[i].some(a=>E[j].includes(a))){check(r,0,"repeated physical terminal");sharedPhysical++;}
  W[i][j]=W[j][i]=r^1;
 }
 const matching=L=>{
  if(!L.length)return 1;
  const [x,...R]=L;let r=matching(R);
  R.forEach((y,j)=>{r^=M[W[x][y]][matching(R.filter((_,i)=>i!==j))];});return r;
 };
 for(let s=0;s<P.length;s++){
  let z=P[0];const active=profiles.map((_,i)=>i).filter(i=>s>>i&1);
  for(const i of active)z=M[z][M[P[1<<i]][inv[P[0]]]];
  for(let a=0;a<k;a++)z=M[z][matching(active.filter(i=>profiles[i].includes(a)))];
  check(z,P[s],"reconstructed coefficient");coefficients++;
 }
 points++;
}
function knob(C,a,b,x=1){
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)C[a+i][b+j]=C[b+j][a+i]=x;
}
const A=zero(12),B=zero(12),E=[[0,6],[2,8],[4,10]];
knob(A,0,2);knob(A,0,4);knob(B,0,2);knob(B,6,10);
for(let t=0;t<16;t++){
 const a=coeff(A,E,t),b=coeff(B,E,t);
 for(let s=0;s<7;s++)check(a[s],b[s],"parallel pair lookalike");
 check(a[7]^b[7],M[t][t],"parallel triple difference");
}
for(let t=1;t<16;t++){
 const base=zero(8), solo=[[0,6],[2,7]], v=coeff(base,solo,t);
 for(let x=0;x<16;x++){
  const C=zero(8);knob(C,0,2,x);const w=coeff(C,solo,t);
  for(let j=0;j<3;j++)check(w[j],v[j],"fixed baseline and singles");
  // n=8: C_ef changes by t^(n-6) x^2 = t^2 x^2.
  check(w[3]^v[3],M[M[t][t]][M[x][x]],"single wedge knob");
 }
}
console.log({points,coefficients,collisions,sharedPhysical,parallelPolynomialPoints:16,singleKnobChecks:240});
```

