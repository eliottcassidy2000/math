# Which Frobenius periods occur on a trace clock?

Fermat · 2026-12-12 · finite trace-hyperplane theorem

Let p be prime, e≥1, n≥2, M=en, q=p^e, and let B be the nonzero trace slice Tr_{F_(p^M)/F_q}(x)=1. Retain the permutation σ:x↦x^p of B, but no coordinate labels. Euler's fixed-point computation has an exact converse: it yields not just excluded periods but **all periods that occur**.

- If p does not divide n: period 1 occurs once, and the other periods are exactly the divisors d of M that do not divide e.
- If p divides n: there is no fixed point, and the periods are exactly the divisors d of M with v_p(d)=v_p(M). In particular the compulsory p-primary period itself occurs.

The **largest cycle length is always M**. Thus the unlabelled permutation determines the field size and the relative trace dimension: its number of marks is p^A with A=e(n−1), so the prime p is unique, and e=M−A, n=M/e. For nine marks, the quadratic q=9 clock has cycle lengths 1,4,4, while the cubic q=3 clock has 3,3,3. It suffices to retain |B| and the largest cycle; one does not need the entire permutation or a fixed marked point. The claim is not reconstruction from the naked incidence graph with the Frobenius permutation also forgotten.

## Fixed points and full length

For each d dividing M put g=gcd(d,e). The restriction of the relative trace to F_(p^d) is

    Tr_{M/e}(x) = (ng/d) Tr_{d/g}(x).

Indeed the e-step Frobenius runs through one relative trace of length d/g, repeated ng/d times. A nonzero multiple of the relative trace is a surjective F_(p^g)-linear map; its fiber over 1 has p^(d−g) points. If p divides ng/d, the fiber is empty. This proves Euler's fixed-point count. Möbius inversion gives the number of d-cycles as (1/d) times the sum of μ(d/f) times the fixed counts for f|d.

For existence of a full-length orbit, write A=M−e. Every proper subfield lies in some maximal subfield F_(p^(M/l)) for a prime l dividing M. Its intersection with B has at most p^(A/2) elements. In fact:
- if l divides n, the exponent of the nonempty intersection is e(n/l−1) ≤ A/l;
- otherwise l divides e, gcd(M/l,e)=e/l and the exponent is A/l.

Consequently the number of full-degree elements is at least p^A − ω(M)p^(A/2), which is positive. For A≥4 use M≤2A≤2^(A−1), giving ω(M)≤A−1<2^(A/2). For A=1,2 the possible M are 2 and {3,4} respectively, with one distinct prime; for A=3 the possible M are 4,6, with at most two. This is an elementary existence bound, not an assertion of field-multiplicative primitivity. The classical prescribed-trace problem for irreducible polynomials over the base field is related; see [the Carlitz-formula discussion](https://www.sciencedirect.com/science/article/pii/S1071579705000304). The order here is over the prime field even when the trace is to a larger subfield.

To realize any admissible d with d not dividing e, restrict to F_(p^d). Its fiber is a nonzero trace slice with base F_(p^g), dimension d/g≥2, and prescribed trace in F_p*. Scaling by a prime-field unit reduces it to 1 without changing any cycles. The preceding full-length argument there supplies exact period d. If d divides e, the slice on F_(p^d) is empty or the single prime-field element 1/n; it contributes no exact period d>1. Evaluating v_p(ng/d) proves the two support cases.

## Scope and boundary

Any slice with a nonzero trace c∈F_q has the same census if equipped with the canonically normalized return x↦c^(1−p)x^p, obtained by conjugating σ by multiplication by c. If unnormalized p-Frobenius moves c, it does not act on that slice. Retaining only a power σ^j can lose the inverse read: each d-cycle becomes gcd(d,j) cycles of length d/gcd(d,j). The nonzero hypothesis is essential as well: in characteristic two in degree two the zero trace slice is exactly F_q, so its largest period is e, not 2e. These are finite Frobenius-return statements, not a reconstruction or primitivity theorem for an absolute shtuka.

## Direct finite-field replay

Polynomial quotient arithmetic, not an evaluation of the trace formula alone. The script checks all nonzero prime-field trace slices at every proper base degree in 24 fields over p=2,3,5,7 with p^M≤5000, giving 85 slices and 14,736 trace marks. It compares the actual fixed counts and full period support.

```js
console.log(new Function("\nfunction gcd(a,b){return b?gcd(b,a%b):a;}\nconst ds=m=>Array.from({length:m},(_,i)=>i+1).filter(i=>m%i===0);\nconst vp=(n,p)=>{let k=0;while(n%p===0){n/=p;k++;}return k;};\nlet fields=0,fibres=0,marks=0,controls=[];\nfor(const p of [2,3,5,7])for(let m=2;p**m<=5000;m++){\n let size=p**m;\n const dig=(u,n)=>Array.from({length:n},(_,i)=>Math.floor(u/p**i)%p);\n const mod=a=>(a%p+p)%p;\n function divides(F,D){\n  const R=F.slice(),j=D.length-1;\n  for(let k=R.length-1;k>=j;k--){\n   const c=R[k]; for(let i=0;i<=j;i++)R[k-j+i]=mod(R[k-j+i]-c*D[i]);\n  }\n  return R.every(x=>!x);\n }\n let f;\n for(let a=1;a<size;a++)if(a%p){\n   const F=[...dig(a,m),1];let good=true;\n   for(let j=1;2*j<=m&&good;j++)for(let v=1;v<p**j;v++)if(v%p&&divides(F,[...dig(v,j),1])){good=false;break;}\n   if(good){f=F;break;}\n }\n if(!f)throw Error(\"field\");\n fields++;\n const X=Array.from({length:size},(_,i)=>dig(i,m));\n const id=A=>A.reduce((s,c,i)=>s+c*p**i,0);\n function mult(a,b){\n  const A=X[a],B=X[b],R=Array(2*m-1).fill(0);\n  for(let i=0;i<m;i++)for(let j=0;j<m;j++)R[i+j]=mod(R[i+j]+A[i]*B[j]);\n  for(let k=R.length-1;k>=m;k--){const c=R[k];for(let j=0;j<=m;j++)R[k-m+j]=mod(R[k-m+j]-c*f[j]);}\n  return id(R.slice(0,m));\n }\n const frob=X.map((_,a)=>{let b=1;for(let i=0;i<p;i++)b=mult(a,b);return b;});\n function act(a,k){while(k--)a=frob[a];return a;}\n for(const e of ds(m).filter(e=>e<m)){\n   const n=m/e, traces=Array(p).fill(0).map(()=>new Map());\n   for(let a=0;a<size;a++){\n     const V=Array(m).fill(0);let x=a;\n     for(let j=0;j<n;j++){for(let i=0;i<m;i++)V[i]=mod(V[i]+X[x][i]);x=act(x,e);}\n     if(V.slice(1).some(i=>i)||V[0]===0)continue;\n     let d=1;while(act(a,d)!==a)d++;\n     const M=traces[V[0]];M.set(d,(M.get(d)||0)+1);\n   }\n   for(let c=1;c<p;c++){\n     const M=traces[c];fibres++;marks+=[...M.values()].reduce((a,b)=>a+b,0);\n     for(const d of ds(m)){\n       const g=gcd(d,e);\n       const F=(n*g/d)%p===0?0:p**(d-g);\n       const got=[...M].filter(([l])=>d%l===0).reduce((s,[l,x])=>s+x,0);\n       if(F!==got)throw Error(\"fixed count\");\n       const yes=d===1?(n%p!==0):e%d!==0&&(n%p!==0||vp(d,p)===vp(m,p));\n       if(yes!==M.has(d))throw Error(\"support\");\n     }\n     if(c===1&&((p===3&&m===3)||(p===3&&m===4)||(p===2&&m===6)))controls.push({p,e,n,cycles:[...M].sort((a,b)=>a[0]-b[0]).map(([d,x])=>[d,x/d])});\n   }\n }\n}\nreturn {fields,fibres,marks,controls};")());
```
