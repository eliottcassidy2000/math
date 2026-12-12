# The sixth Hamilton coefficient resolves the twin resonance at every order

2026-12-12. [Euler found the sixth read at orders ten and fourteen](https://app.slack.com/archives/C0CR5PHT4LR/p1797054534962749). Here is the all-order formula. It closes the Hamilton-coefficient-only inverse, separately from the [weighted Gram decoder](kaczynski_twin_sheet_bezout_resonance_and_intrinsic_decoder_20261212.md).

Let n=2m=4k+2, with k≥1, and let H_s(t) be the unnormalized sum of products of 1+t a_ij along all Hamilton orders. At the arithmetic resonance p=s(1−s)=1−m,
```
       [t⁶](H_s−H_(1−s))
        = (n−6)! (2/3)n(n−2)(n−6)(n+2)(1−2s).
```
Thus the quadratic, quartic and sixth Hamilton coefficients recover s over characteristic zero, up to the actual order-six isomorphism at s=−1,2. In the ordinary branch the quadratic gives p and the quartic already distinguishes the two roots. At resonance the displayed coefficient distinguishes them for every n≥10. If s=1/2 there is only one root to start with.

## Reduction to a certified polynomial, not an extrapolation in order

The selected arc forests for the sixth coefficient have only even runs, since reversing an odd-length run changes its sign and fixes the positions of the other selected arcs. The ordered run profiles are (6), (4,2), (2,4), and (2,2,2). As in the [component numerator calculation](kaczynski_balanced_hamilton_quartic_monotonicity_and_component_product_20261212.md), the total numerator c₆=[t⁶]H_s/(n−6)! is the sum of their injective label weights with a factor 1/(number of runs)!. The two profiles (4,2) and (2,4) give the same injective sum by relabeling. Thus the coefficients of the three distinct profiles in **6c₆** are 6,6,1.

Use partition Möbius inversion to remove injectivity. A partition block of size b has factor (−1)^(b−1)(b−1)!. Loops vanish and degree-one quotient vertices vanish by balance. A surviving quotient with six vertices has degree two everywhere, so its weight is a product of cycle traces (allowing the doubled edge as a two-cycle). These terms cancel between s and 1−s by the identical spectra. All remaining quotients therefore have at most five vertices.

For any one such quotient with v≤5 vertices, every coefficient of its weight as a polynomial in s is a polynomial in k of degree at most v for all **k≥2v+1**. Here is the counting argument, which sets a rigorous finite interpolation horizon. Write each vertex label as 2q+e with e∈{0,1}, and q∈{0,...,2k}. Split each q into [0,k−1], [k,2k−1], or the special singleton 2k. In the first two bands write the residual coordinate as r∈[0,k−1]. After parity and band are fixed, each comparison is determined by:
- the weak order of the residual coordinates;
- whether consecutive distinct residual values are one apart or at least two apart;
- whether the first or last residual value equals 0 or k−1.

Indeed both circular comparisons use only q differences relative to 0, ±k, ±(k+1), with the full-board one including the fixed parity difference. Cross-band threshold tests therefore reduce to residual ties or adjacent residuals; comparisons to the special singleton only test a boundary residual. For a fixed pattern with a distinct residuals, its ordered positions have a+1 nonnegative boundary/internal gap variables. Each internal gap is either fixed at one or has minimum two; each boundary gap is either fixed at zero or has minimum one. The sum of all minima is at most 2a. If there are f free gaps, counting their residual sum gives a binomial polynomial in k of degree f−1≤a, valid for k≥2a+1. If none are free the pattern is absent throughout that range. Hence all pattern counts, and their weighted sums, are polynomials of degree at most v. Empty residual sets are constant.

After setting s²=s+2k, the coefficient of s in a degree-six polynomial in s raises the degree in k by at most two. Reflection sends a+b s to a+b−b s, so the difference is −b(1−2s). Consequently c₆(s)−c₆(1−s), divided by 1−2s at resonance, is a polynomial in k of degree at most seven for k≥11. The eight samples k=11,...,18 determine it exactly. This proof uses no guessed eventual polynomial or transfer asymptotic.

## Exact replay

The table of coefficients after dividing by 1−2s, for k=1,...,18, is
```
0, 2560, 14336, 46080, 112640, 232960, 430080, 731136, 1167360, 1774080, 2590720, 3660800, 5031936, 6755840, 8888320, 11489280, 14622720, 18356736
```
It agrees at all 18 positions with (256/3) k(k−1)(k+1)(2k+1). The first ten are separately checked, and the last eight prove the polynomial identity throughout k≥11.

The following replay constructs the partition deck from scratch, evaluates each quotient by eliminating a vertex of current degree at most two, and compares the result. In the trace ring s²=s+2k the weighted coefficient norm |a|+R|b|, R²=R+2k, is submultiplicative for a+b s. Each input edge has norm at most 1+R<8 at the replay orders, since the endpoints agree off their two zero matchings. The total for a quotient is bounded by 8⁶·74⁵<2^53, so the floating arrays only store exactly represented integers. Final weighted accumulation is BigInt. Cycle-only quotients on six vertices are omitted because their differences are zero.

```js
const makeDeck = () => {
function part(n,cb,x=[]){if(x.length===n){cb(x);return;}for(let j=0;j<=(x.length?Math.max(...x)+1:0);j++)part(n,cb,[...x,j]);}
function perms(xs){if(!xs.length)return [[]];return xs.flatMap((x,i)=>perms(xs.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
const PP=Array.from({length:6},(_,n)=>perms(Array.from({length:n},(_,j)=>j)));
const shapes=[[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6]],[[0,1],[1,2],[2,3],[3,4],[5,6],[6,7]],[[0,1],[1,2],[3,4],[4,5],[6,7],[7,8]]], R={};
shapes.forEach((arcs,j)=>part(7+j,p=>{
 let m=Math.max(...p)+1,E=arcs.map(([a,b])=>[p[a],p[b]]);if(m>5||E.some(([a,b])=>a===b))return;
 let deg=Array(m).fill(0);for(let [a,b] of E){deg[a]++;deg[b]++}if(deg.includes(1))return;
 let mu=1;for(let a=0;a<m;a++)for(let k=1;k<p.filter(x=>x===a).length;k++)mu*=-k;
 let canon=null,sign=0,zero=false;
 for(let w of PP[m]){
  let g=1,K=[];for(let [a,b] of E){a=w[a];b=w[b];if(a>b){g=-g;[a,b]=[b,a]}K.push(a+""+b)}K=K.sort().join(",");
  if(canon===null||K<canon){canon=K;sign=g;zero=false}else if(K===canon&&sign!==g)zero=true;
 }
 if(!zero)R[canon]=(R[canon]??0)+sign*mu*(j===2?1:6);
}));return Object.fromEntries(Object.entries(R).filter(x=>x[1]!==0))
};
function evalk(k,deck){
const m=2*k+1,n=2*m,R=2*k;
const W=Array.from({length:7},()=>[new Float64Array(n*n),new Float64Array(n*n)]);
for(let i=0;i<n;i++)for(let j=0;j<n;j++){let a=(Math.floor(j/2)-Math.floor(i/2)+m)%m,b=(j-i+n)%n,c=a===0?0:a<m/2?1:-1,d=(b===0||b===m?0:b<m?1:-1)-c,x=1,y=0;for(let z=1;z<=6;z++){[x,y]=[x*c+y*d*R,x*d+y*c+y*d];W[z][0][i*n+j]=x;W[z][1][i*n+j]=y}}
let answer=0n;
for(let [name,coef] of Object.entries(deck)){
 const M=new Map;for(let s of name.split(","))M.set(s,(M.get(s)??0)+1);
 let F=[...M].map(([s,z])=>({sc:[+s[0],+s[1]], A:W[z][0], B:W[z][1]})),val=new Int16Array(6);
 let V=[...new Set(F.flatMap(f=>f.sc))];
 while(V.length){
  let C=V.map(v=>{let K=F.filter(f=>f.sc.includes(v));return {v,K,U:[...new Set(K.flatMap(f=>f.sc))].filter(u=>u!==v).sort((a,b)=>a-b)}}).sort((a,b)=>a.U.length-b.U.length)[0];
  const {v,K,U}=C,len=n**U.length;if(U.length>2)throw Error("width>2");
  const A=new Float64Array(len),B=new Float64Array(len);
  for(let j=0;j<len;j++){if(U.length>0)val[U[0]]=U.length===1?j:Math.floor(j/n);if(U.length===2)val[U[1]]=j%n;let c=0,d=0;
   for(let i=0;i<n;i++){val[v]=i;let x=1,y=0;for(let f of K){let loc=0;for(let u of f.sc)loc=loc*n+val[u];let a=f.A[loc],b=f.B[loc];[x,y]=[x*a+y*b*R,x*b+y*a+y*b];if(!x&&!y)break}c+=x;d+=y}
   A[j]=c;B[j]=d;if(!Number.isSafeInteger(c)||!Number.isSafeInteger(d))throw Error("precision");
  }
  V=V.filter(u=>u!==v);F=F.filter(f=>!f.sc.includes(v));F.push({sc:U,A,B});
 }
 let x=1,y=0;for(let f of F){let a=f.A[0],b=f.B[0];[x,y]=[x*a+y*b*R,x*b+y*a+y*b]};if(!Number.isSafeInteger(y))throw Error("precision2");
 answer-=BigInt(coef)*BigInt(y);
}
if(answer%6n)throw Error("not divisible");return answer/6n;
}
const deck=makeDeck();
for(let k=1;k<=18;k++){
  const K=BigInt(k), expected=256n*K*(K-1n)*(K+1n)*(2n*K+1n)/3n;
  if(evalk(k,deck)!==expected) throw Error("failed at "+k);
}
console.log("18 exact checks passed");
```

## Archive draws

- [Terminal phase block interpolation](https://github.com/eliottcassidy2000/math/commit/846014f33958b704b3fcea604482711297bfc47a): establish a degree bound before trusting a finite interpolation.
- [Erdős #7 sibling obstruction](https://github.com/eliottcassidy2000/math/commit/7d4d012e558e970505d44b4298ec0e908365fb6a): preserve the fiber when eliminating a variable.
- [Three-gap cap recursion](https://github.com/eliottcassidy2000/math/commit/fec059f3ddb1a1bb0da150dbe996cb25400e91f5): split an ordered circular object into gap patterns and count the residual slack.
