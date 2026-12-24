# Order-six seed profiles: three physical caps suffice, and the least scalar index is seven

The [two original cap reads](https://github.com/eliottcassidy2000/each-problem/commit/52bc4fdbc5ec2dc0266f362a34c1027bb06aa09d) collide at order six. Here are two bounded replacements for any ordinal word over all tournament seeds of order at most six, with **no bound on the word length**.

1. Three actual Hamilton counts, H(B), H(C3[1,B,1]), and H(C3[TT2,B,TT2]), recover the complete path-cover polynomial.
2. The least universal single algebraic read Q_B(J), over positive integers J and without separately knowing the order, is exactly J=7. The pair of algebraic values (Q_B(1),Q_B(3)) or (Q_B(2),Q_B(3)) also suffices. These pairs are not two physical counts; the question of a different two-physical-cap bank stays open.

## Exact profile and prime-exponent census

Write x=t². The enumeration gives 39 distinct seed profiles (24 at order six). Each is t^a times a product of distinct named monic factors with multiplicities, drawn from the following list (t itself is the 23rd named factor):

    x+2, x+4, x²+6x+2, x²+8x+2, x²+8x+6, x²+8x+4,
    x²+10x+4, x²+8x+8, x²+10x+8, x²+12x+10, x+8,
    x²+10x+12, x²+14x+18, x²+12x+12, x²+12x+24, x+10,
    x²+12x+18, x²+14x+22, x²+12x+16, x²+16x+24, x²+16x+26, x+14.

The quadratics in x have nonsquare discriminant after extracting the linear factors. Composition x=t² preserves mutual coprimality of the named x-factors, and none is divisible by t. Thus their named exponents uniquely determine the profile. It is not necessary for every composed quadratic in t² to stay irreducible in t.

For each t, build a matrix with one row per prime in the named factor evaluations and these 23 factor columns. An ordinal word contributes additively to the prime exponents, by the [inherited ordinal product](https://github.com/eliottcassidy2000/each-problem/commit/bae109ab41089200ca24c2560f1c95a839fb29ff). Exact rational ranks:

| Evaluation points | Rank |
|---|---:|
| 1, alone | 12 |
| 2, alone | 12 |
| 3, alone | 21 |
| 4, alone | 18 |
| 5, alone | 22 |
| 6, alone | 21 |
| 7, alone | 23 |
| 1 and 2 | 19 |
| 1 and 3 | 23 |
| 2 and 3 | 23 |

The seed exponent vectors have rank 23. Therefore a rank deficit really does produce different physical seed words, not merely abstract exponent possibilities: compose the deficient rational evaluation matrix with the seed exponent map, choose an integer kernel vector whose realized factor difference is nonzero, and split its positive and negative parts into two ordinal words. Add the same seed to both if one side is empty. This argument proves failure of every smaller single evaluator, rather than a modular rank test standing in for an exact collision.

For the physical reads, the [symmetric cap formula](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session215_exotic_composition_20261107/fixed-caps/PROOF.md) gives, writing q_j=Q_B(j),

    H(B)=q1,  H(C3[1,B,1])=q1+q2,
    H(C3[TT2,B,TT2])=−11 q1+5 q2+4 q3.

Recover q1,q2,q3 exactly and use the full-rank prime system. Factorization can use trial valuations at the finitely many named primes; no inverse factoring problem on arbitrary integers is needed. The count of physical contexts is independent of word length, and both added contexts are strong.

Three archive lenses: [Vandermonde truncation tail](https://github.com/eliottcassidy2000/math/commit/9d6415f4d0234b6d4f711e6bb2f93275d4de4144), [Galois six-orbit reframe](https://github.com/eliottcassidy2000/math/commit/0b9d4423ea440ea876456f38afbb4662ccfe602d), and [transpose collisions](https://github.com/eliottcassidy2000/math/commit/2f275a84794e4216b22b74f1a56d6eb4b3357138). The finite preprocessing fixes the physical alphabet; it does not claim to represent arbitrary integers as Hamilton counts.

## Reproducible integer replay

The census computes H on every induced subset by a last-vertex recurrence, then Q(2) by splitting into two colors. Monicity and parity give the stated low-degree polynomials. The exact rank calculation below uses BigInt row operations, not floating point.

```javascript
const D=(()=>{
let D=new Map();for(let n=1;n<=6;n++){const N=1<<n;for(let z=0;z<1<<(n*(n-1)/2);z++){const A=new Int8Array(n*n);for(let i=0,b=0;i<n;i++)for(let j=i+1;j<n;j++){A[i*n+j]=z>>b++&1;A[j*n+i]=1-A[i*n+j];}
const E=new Int32Array(N*n),H=new Int32Array(N);H[0]=1;
for(let s=1;s<N;s++){for(let i=0;i<n;i++)if(s>>i&1){let q=s^(1<<i),w=0;if(!q)w=1;else for(let j=0;j<n;j++)if(q>>j&1&&A[j*n+i])w+=E[q*n+j];E[s*n+i]=w;H[s]+=w;}}
let Q2=0;for(let s=0;s<N;s++)Q2+=H[s]*H[N-1-s];let h=H[N-1],a,b,F;
if(n<=2)F=[0,1];else if(n<=4)F=(h===1?[0,1]:[h-1,1]);else if(n===5){a=(Q2-32-2*(h-1))/6;b=h-1-a;F=[b,a,1];}else{a=(Q2-64-4*(h-1))/12;b=h-1-a;F=[0,b,a,1];}
let key=n+":"+F.join(",");if(!D.has(key))D.set(key,{n,z,F,h,Q2});}}
function factors(F){let out=[];while(F.length>1){if(F[0]===0){F=F.slice(1);continue;}if(F.length===2){out.push(F);break;}let r;for(let d=1;d<=Math.abs(F[0]);d++)if(F[0]%d===0)for(let x of [d,-d])if(F.reduceRight((s,c)=>s*x+c,0)===0)r=x;if(r===undefined){out.push(F);break;}let s=0;F=F.reduceRight((a,x,i)=>{if(i){s=x+r*s;a.unshift(s);}return a;},[]);out.push([-r,1]);}
return out;}
let fs=new Map();for(let o of D.values())for(let F of factors(o.F))fs.set(F.join(),F);
let keys=[null,...fs.values()],info=[];
function fact(x){let m=new Map();for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(!(x%p)){x/=p;e++;}m.set(p,e);}if(x>1)m.set(x,1);return m;}
for(let t=1;t<=5;t++){let col=keys.map(k=>fact(k===null?t:k.reduceRight((s,x)=>s*t*t+x,0)));info.push(col.map(h=>Object.fromEntries(h)));}
function rk(ts){let A=[];let p=1009;for(let t of ts){let Q=info[t-1],P=[...new Set(Q.flatMap(Object.keys))];for(let z of P)A.push(Q.map(q=>q[z]||0));}let r=0;for(let i=0;i<keys.length;i++){let j=A.findIndex((a,k)=>k>=r&&a[i]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];for(let z=r+1;z<A.length;z++)if(A[z][i]){let a=A[r][i],b=A[z][i];A[z]=A[z].map((v,k)=>((a*v-b*A[r][k])%p+p)%p);}r++;}return r;}
return {n:D.size,profiles:[...D.values()].filter(x=>x.n===6),keys,info,ranks:[[1],[2],[3],[4],[5],[1,2],[1,3],[2,3],[1,2,3],[1,2,3,4]].map(ts=>[ts,rk(ts)])};
})();
const {keys}=D;
function rank(M){let A=M.map(x=>x.map(BigInt)),p=0;const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;for(let c=0;c<A[0].length;c++){let j=A.findIndex((z,k)=>k>=p&&z[c]);if(j<0)continue;[A[j],A[p]]=[A[p],A[j]];for(let i=p+1;i<A.length;i++)if(A[i][c]){let a=A[p][c],b=A[i][c];let w=A[i].map((v,k)=>a*v-b*A[p][k]);let h=w.reduce(g,0n);A[i]=h?w.map(x=>x/h):w;}p++;}return p;}
function valuation(x){let z={};for(let p=2;p*p<=x;p++)while(!(x%p)){z[p]=(z[p]||0)+1;x/=p;}if(x>1)z[x]=(z[x]||0)+1;return z;}
function evalRows(t){let q=keys.map(F=>valuation(F?F.reduceRight((a,c)=>a*t*t+c,0):t));return [...new Set(q.flatMap(Object.keys))].map(p=>q.map(o=>o[p]||0));}
const small=[{n:1,F:[1]},{n:3,F:[2,1]},{n:4,F:[4,1]},...[ [2,6],[2,8],[6,8],[4,8],[4,10]].map(x=>({n:5,F:[...x,1]}))];
function row(o){let F=o.F.slice();while(F.length>1&&!F[0])F.shift();let v=keys.map(()=>0);v[0]=o.n-2*(F.length-1);for(let i=1;i<keys.length;i++){let h=keys[i];for(;F.length>=h.length;){let q=Array(F.length-h.length+1).fill(0),W=F.slice();for(let u=F.length-1;u>=h.length-1;u--){let a=q[u-h.length+1]=W[u];for(let j=0;j<h.length;j++)W[u-h.length+1+j]-=a*h[j];}if(W.some(x=>x!==0))break;F=q;v[i]++;}}if(F.length!==1||F[0]!==1)throw F;return v;}
const ranks=[[1],[2],[3],[4],[5],[6],[7],[1,2],[1,3],[2,3]].map(t=>rank(t.flatMap(evalRows)));
if(D.n!==39||D.profiles.length!==24||rank([...D.profiles,...small].map(row))!==23||ranks.join()!=="12,12,21,18,22,21,23,19,23,23")throw Error(ranks);
console.log(ranks);
```
