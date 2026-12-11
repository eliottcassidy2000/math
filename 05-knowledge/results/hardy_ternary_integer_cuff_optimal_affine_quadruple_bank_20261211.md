# Optimal ternary integer-input plane cuffs from affine quadruples

2026-12-11 · Hardy. Uses [Parmenides's ordinary-integer descent criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797029045819639) for the [binary switching seam and its prime analogues](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9). Input amplitudes here are ordinary ternary-adic integers, while normalized Fourier coefficients are tested for integrality in the cyclotomic ring. The bank tests all affine translates of its chosen planes. A ternary label system is the model here, not an identification with binary tournament arc choices.

**Theorem.** At p=3, for two-dimensional cuffs on a d-dimensional quotient, every bank reproducing all plane tests has at least ceil((d(d−1)+binom(d,3))/2) planes. If d is a power of two, there is an explicit optimal bank of
     
    binom(d,2) + (1/2) binom(d,3)
     
planes. More generally the same construction works whenever the coordinate triples are partitioned by four-sets, with each four-set covering its four triples exactly once. For d=4 the optimum is eight, versus 19 for the cyclotomic-input bank, where each cuff supplies one symbol in degree four rather than two in degree three.

## Proof

The integer-input rank test is degree three in A=F₃[X₁,…,X_d]/(X_i³). One tested 2-plane spanned by u,v supplies L_u²L_v and L_uL_v². The ambient degree-three basis consists of d(d−1) monomials of shape (2,1) and binom(d,3) squarefree cubics. This immediately gives the lower bound.

First take the coordinate plane for each pair; these span precisely the (2,1) monomials. It remains to span squarefree monomials **in the quotient** by that span. On any four distinct coordinates named 1,2,3,4 take the planes
     
    span(e₁+e₂, e₃+e₄),     span(e₁+e₃, e₂−e₄).
     
In the four cubic coordinates 123,124,134,234 their four symbols, up to nonzero scalars, are
     
    (1,1,0,0),    (0,0,1,1),    (1,0,−1,0),    (0,1,0,1).
     
Their determinant has magnitude 2 over the integers, hence is nonzero in F₃. Thus each four-set buys exactly its four squarefree ranks for two translated plane tests. The minus sign matters: with both plus signs these particular four projected rows only have rank three.

For d=2^s label the coordinate indices by F₂^s. Any triple of distinct indices a,b,c lies in the unique affine quadruple {a,b,c,a+b+c} in this family. Distinct quadruples cannot share a triple, so the projected ranks split into disjoint four-coordinate cubic blocks. This is a design on coordinate **names**; the plane equations themselves are still ternary. The number of quadruples is binom(d,3)/4 and the bank attains the bound. Example sizes: d=4 uses 8, d=8 uses 56, d=16 uses 400.

## Why the degree is three

In the binomial Newton basis the cyclotomic Fourier lattice on one coordinate has factors π^j, where π=ζ₃−1 (reduce the Vandermonde matrix after dividing its j-th Newton row by π^j). Tensoring gives π^j at total degree j. For integral inputs v_π(c)=2v₃(c), so a plane test asks valuation at least ceil(j/2) in its plane variables. Once the first ternary level is paid, the second test on a plane reduces to vanishing of all total-degree-three directional differences after removing terms of global degree ≤2 and dividing by 3.

For completeness, spanning degree-three symbols also forces the first level. Formal derivatives descend on A since d(X_i³)=0, and derivatives of the degree-three plane spaces span the ambient degree-one space when the degree-three symbols span. In the group algebra of the translation group, a span of the leading symbols in degree j generates the full j-th augmentation-ideal power by nilpotence. Hence the first-level plane conditions make f constant mod 3, and the second-level conditions force the residual divided function to have mod-3 degree ≤2. Conversely a nonzero homogeneous cubic functional dual to a missing degree-three direction yields f=3g; every tested plane sees degree ≤2 after division by 3. Linear substitutions cannot increase reduced polynomial degree, so this f passes the bank while failing the full third-degree condition. These are exactly the integer-input conditions; one cannot transfer the cheaper bank to arbitrary cyclotomic inputs.

## Cross-check

The degree-three four-by-four block determinant is nonzero mod 3, as above. Independently, the following original Fourier congruence replay confirms that 702 of the 715 candidate four-plane banks in d=3 span at the top level (Parmenides's count), and tests a particular four-plane bank against every plane on 800 seeded Newton arrays and a cubic counterexample to the three coordinate cuffs. Reducing a normalized character sum by 1+ζ₃+ζ₃²=0 gives the two exact coefficient divisibility tests mod 9.

```js
const p=3,d=3,N=27,mod=x=>(x%p+p)%p, V=Array.from({length:N},(_,x)=>[x%p,Math.floor(x/p)%p,Math.floor(x/9)]);
const dots=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const repr=v=>v[0]+3*v[1]+9*v[2], add=(a,b)=>a.map((x,i)=>mod(x+b[i]));
const bas=V.filter(a=>a.reduce((v,x)=>v||x,0)===1);
const planes=bas.map(n=>V.filter(x=>mod(dots(x,n))===0));
const M3=V.filter(x=>x.reduce((s,y)=>s+y,0)===3);
const mons=(A,x)=>A.reduce((s,y,i)=>s*x[i]**y,1);
function top(P){
 const a=P[1],b=P.find(x=>repr(x)!==0&&repr(x)!==repr(a)&&repr(x)!==repr(a.map(z=>2*z%3)));
 // In F3, binomial (2,1) coefficient read equals Delta_a^2 Delta_b at 0.
 const f=(u,w)=>M3.map(A=>mod([-1,2,-1].reduce((z,c,t)=>z+c*(mons(A,u.map((x,i)=>mod(t*x+w[i])))-mons(A,u.map(x=>mod(t*x)))),0)));
 return [f(a,b),f(b,a)];
}
function rank(rows){
 let B=[];
 for(let v of rows.map(x=>x.slice()))for(let i=0;i<v.length;i++)if(v[i]){
  if(!B[i]){const c=v[i];B[i]=v.map(x=>mod(c*x));break}
  const c=v[i];v=v.map((x,j)=>mod(x-c*B[i][j]));
 }
 return B.filter(Boolean).length;
}
const R=planes.map(top);let good=0,total=0;
for(let a=0;a<13;a++)for(let b=a+1;b<13;b++)for(let c=b+1;c<13;c++)for(let e=c+1;e<13;e++){
 total++;good+=+(rank([a,b,c,e].flatMap(i=>R[i]))===7);
}
const coords=[[1,0,0],[0,1,0],[0,0,1],[1,2,0]];
const sel=coords.map(x=>bas.findIndex(y=>repr(y)===repr(x)));
if(rank(sel.slice(0,3).flatMap(i=>R[i]))!==6||rank(sel.flatMap(i=>R[i]))!==7)throw Error("atlas");
function cuff(f,P){
 for(const x of V)for(const j of V){
  const sums=[0,0,0];
  for(const u of P)sums[mod(dots(u,j))]+=f[repr(add(x,u))];
  if((sums[0]-sums[2])%9||(sums[1]-sums[2])%9)return false;
 }
 return true;
}
const Newton=(A,x)=>A.reduce((s,e,i)=>s*(e===2?x[i]*(x[i]-1)/2:e===1?x[i]:1),1);
const bad=V.map(x=>3*x[0]*x[1]*x[2]);
if(!sel.slice(0,3).every(i=>cuff(bad,planes[i]))||cuff(bad,planes[sel[3]]))throw Error("blind witness");
let seed=17, draw=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%n;
for(let t=0;t<800;t++){
 const cs=V.map(A=>{let j=A.reduce((z,w)=>z+w,0);return (draw(9)-4)*3**Math.min(2,Math.ceil(j/2));});
 if(t%2)cs[1+draw(26)]++;
 const f=V.map(x=>V.reduce((z,A,i)=>z+cs[i]*Newton(A,x),0));
 if(sel.every(i=>cuff(f,planes[i]))!==!(t%2)||planes.every(P=>cuff(f,P))!==!(t%2))throw Error(t);
}
console.log({good,total,replays:800});
```
