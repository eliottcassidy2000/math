# The local residue constructor and a finite floor-loss law

2026-12-19. Follow-up to [locating the reduction field](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12bf2247735bdaefa4be4980ebffc87cf9f25f45/research/heraclitus-exterior-power-clipped-defect-threshold.md). Original archive and reading edition are pinned. This pass finds an actual constructor proof of the field for the rational full model, not a global geometric interpretation.

| Source step | Original Lean | Reading edition |
|---|---|---|
| Pointwise assembly | [M27266:35–63](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M27266.lean#L35-L63), `w606551` | [PlaceConstructionAndConeInput:41–69](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/P/PlaceConstructionAndConeInput.lean#L41-L69) |
| Pass from the prime field to its algebraic closure | [M80899:16–20](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M80899.lean#L16-L20) and [M02538:47–65](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M02538.lean#L47-L65) | [AlgClosurePointReductionExistence:21–25](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/A/AlgClosurePointReductionExistence.lean#L21-L25) |
| Compose the residue map with the place embedding and prove the comparison | [M50916:19–39, 89–98](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50916.lean#L19-L39), `v040221` and private `w738573` | [ModPrimePointReductionExistence:23–45, 95–104](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/M/ModPrimePointReductionExistence.lean#L23-L45) |

At the prime field stage `v040221=r.ρ.comp b.w199037`. The proof component `r.w271187` commutes with the integer-matrix image, and monotonicity of the residue map supplies the first inequality. The residue relative value then rewrites via `r.w666669` to the place relative value after adjoining the lower element to the image. Antitonicity in the second slot supplies the bound. The construction of `w683437` also lifts the finite-renaming group action; it uses a separately obtained closed-place reduction `D.R.T.w554955`. The exact rewrite is [M54380:88–102](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M54380.lean#L88-L102), or [rel_reduce_eq_rel_join_low](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/R/ReductionsOfClosedTheoriesAndLiftedActions.lean#L94-L108). The same original module's [lines 80–82](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M54380.lean#L80-L82) identify the next unresolved input for the ledger: `w554955` maps the nonempty local lift `w209515 P h` through `w538847` to reduction data. The subsequent base change keeps this inequality. Thus the bound is supplied as a field at the user-facing model boundary, but the full-model constructor builds it out of place reduction and relative calculus. This audit has not established what geometric object would furnish this structure.

## Ordinary finite-dimensional comparison, with an exact random-floor count

Let A⊂B⊂V over F_q, with dimensions a,b,n. Switch here to the convention that the image is A and its comparison enlargement is B. Quotient by a linear floor C of dimension c. If u=dim(A∩C) and t=dim(B∩C), the dimension defect lost upon quotienting is exactly t−u:

```
dim(B/A) − dim((B+C)/(A+C)) = dim(B∩C) − dim(A∩C).
```

This is the dimension formula for the joining operation, or the kernel of the quotient-induced map on B/A. It also covers the case of a floor already in B. It is a finite linear analogue, not a distribution assumed by the Lean axiom.

For a uniformly chosen c-plane C, the following exact *counts* give its joint losses. Write [n k]_q for the Gaussian binomial. The number with intersections (u,t) is

```
[a u]_q [b−a t−u]_q [n−b c−t]_q q^((a−u)(t−u)+(b−t)(c−t)).
```

To prove it, first choose A∩C. Choose the image of B∩C in B/A, and lift it by the graph of a map into A/(A∩C). This gives the first two binomials and the first exponent. Then choose the image of C in V/B and lift it by a graph into B/(B∩C), giving the remaining factors. Summing over pairs with t−u=d and dividing by [n c]_q gives the exact distribution of the lost defect d. For q=2, (n,a,b,c)=(6,1,4,2), the 651 possible floors split as 280, 343, 28 for losses 0,1,2. This gives a sharp probabilistic diagnostic for forgetting residue-image defects with ordinary comparison flags.

## Exact replay

```js
function run(){
 let tests=0,spaces=0, example;
 const mod=(x,q)=>(x%q+q)%q;
 const rank=(M,q)=>{
  if(!M.length)return 0;
  M=M.map(v=>v.slice());let r=0;
  for(let j=0;j<M[0].length&&r<M.length;j++){
   let i=r;while(i<M.length&&!M[i][j])i++;if(i===M.length)continue;
   [M[i],M[r]]=[M[r],M[i]];const inv=M[r][j]===1?1:2;
   for(i=r+1;i<M.length;i++)if(M[i][j]){const a=M[i][j]*inv;
    for(let k=j;k<M[0].length;k++)M[i][k]=mod(M[i][k]-a*M[r][k],q);}
   r++;
  }return r;
 };
 const g=(n,k,q)=>{if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=q**BigInt(n-i)-1n;b*=q**BigInt(k-i)-1n;}return a/b;};
 function* choices(n,k,s=0,z=[]){if(!k){yield z;return;}for(let i=s;i<=n-k;i++)yield* choices(n,k-1,i+1,[...z,i]);}
 for(const [q,nMax] of [[2,6],[3,4]])for(let n=0;n<=nMax;n++){
  const e=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Number(i===j)));
  for(let c=0;c<=n;c++){
   const H=new Map();let count=0;
   for(const p of choices(n,c)){
    const R=p.map(i=>e[i].slice()), cells=[];
    for(let i=0;i<c;i++)for(let j=p[i]+1;j<n;j++)if(!p.includes(j))cells.push([i,j]);
    for(let x=0;x<q**cells.length;x++){
     let w=x;for(const [i,j] of cells){R[i][j]=w%q;w=Math.floor(w/q);}
     const I=e.map((_,d)=>c+d-rank([...R,...e.slice(0,d)],q));I.push(c);
     for(let a=0;a<=n;a++)for(let b=a;b<=n;b++){
      const u=I[a],t=I[b],k=[a,b,u,t].join(",");H.set(k,(H.get(k)??0n)+1n);
     }
     count++;
    }
   }
   if(BigInt(count)!==g(n,c,BigInt(q)))throw Error("Grassmann enumeration");spaces+=count;
   const qn=BigInt(q);
   for(let a=0;a<=n;a++)for(let b=a;b<=n;b++)for(let u=0;u<=a;u++)for(let t=u;t<=Math.min(b,c);t++){
     let z=g(a,u,qn)*g(b-a,t-u,qn)*g(n-b,c-t,qn)*qn**BigInt((a-u)*(t-u)+(b-t)*(c-t));
     if(z!==(H.get([a,b,u,t].join(","))??0n))throw Error("joint formula");
     tests++;
   }
   if(q===2&&n===6&&c===2){
    example=[0n,0n,0n];for(let u=0;u<=1;u++)for(let t=u;t<=2;t++)example[t-u]+=H.get([1,4,u,t].join(","))??0n;
    example=example.map(String);
   }
  }
 }
 return {tests,spaces,example};
}
const result=run();
if(result.tests!==3010||result.spaces!==3539||String(result.example)!=="280,343,28")throw Error("census");
```
