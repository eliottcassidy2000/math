# First odd Smith defects of two physical runner masks at radius 1/16

For coprime (P,L\ge2) and (Q=PL), let columns and rows index the residues of a single time numerator (t) modulo (L,P). The bad entry is 1 iff at least one of the two distinct unit speeds satisfies the strict threshold at time (t/Q). A unit rescaling of time and changing either speed's sign are row/column relabelings, so we may use speeds 1 and (s), (2\le s\le Q/2), gcd(s,Q)=1. The replay harmlessly includes the coincident pair s=1 as well; it is not an attaining case.

The first Q supporting an invariant factor divisible by the indicated prime is:

| Prime | Q | Example (P,L;s) | Nonunit bad factors | Nonunit factors after adjoining all complements |
|---:|---:|:---|:---|:---|
| 3 | 130 | (10,13;11) | 3 | none |
| 5 | 156 | (12,13;7) | 5 | none |
| 7 | 240 | (15,16;53) | 2,14 | 2,14 |
| 11 | 323 | (17,19;83) | 11 | none |
| 13 | 240 | (15,16;13) | 13 | 65 |

Here “none” does not assert that every column direction is recovered. The rank rises by one without changing the torsion on the first 7-board. On the last board the rank rises from 15 to 16 but the quotient changes from Z ⊕ Z/13 to Z/65: the single complementary direction introduces 5 and leaves 13. On the transposed 16-by-15 board it instead leaves Z/13 unchanged. The all-ones read is exactly the extra row, because a row plus its complement is all ones. This is different from the [consecutive orbit window](https://github.com/eliottcassidy2000/math/blob/77f1d4ea4a4fba5d8f1bc8faff82e349fb0e91d6/research/ramanujan-lonely-runner-joined-crt-orbit-smith-law.md) and the [two-hit graph law](https://github.com/eliottcassidy2000/math/blob/961f9084b4331f58ffdbdf83159bde1bbfa51463/research/hardy-lonely-runner-complement-read-joined-torsion-law.md). It complements the [first deep dyadic census](https://github.com/eliottcassidy2000/math/blob/dcf369341d2968e940c550a1d610f2d9a85d9867/research/lonely-runner-joined-crt-first-deep-smith-torsion-and-physical-repair.md), the [odd factors at radii approaching 1/16](https://github.com/eliottcassidy2000/math/blob/348fce345c347c52bb0ae1592130fcd2e9a0da8f/research/lonely-runner-crt-arbitrary-odd-torsion-near-sixteenth.md), and the [fixed-radius multiplicity construction with more speeds](https://github.com/eliottcassidy2000/math/blob/94868be49d55c2d66a36a60a1ec0f74e31441a04/research/lonely-runner-fixed-radius-crt-orbit-torsion-disjoint-rows.md).

Replay: reduce unit pivots (checked safe integers); compute rational rank of the remaining integer matrix by exact cross multiplication and gcd normalization, then test modular rank. The modular drop detects divisibility of a nonzero Smith factor, not mere rational rank deficiency. The second routine independently computes determinantal divisors of the small residual corners in the five examples; the isolated unit pivots do not affect those divisors. The first-denominator census includes both factor orders and all residues up to sign.

```js
const census=(M,ps,min=2)=>{const gcd=(a,b)=>b?gcd(b,a%b):a;const D={};let num=0,boards=0;
for(let Q=min;Q<=M;Q++)for(let P=2;P<Q;P++)if(Q%P===0&&gcd(P,Q/P)===1){
const L=Q/P, K=Math.floor((Q-1)/16);const s0=[];for(let x=-K;x<=K;x++)s0.push((x+Q)%Q);
for(let s=1;s<=Q/2;s++)if(gcd(s,Q)===1){boards++;
 const A=Array.from({length:P},()=>new Uint8Array(L));for(const t of s0)A[t%P][t%L]=1;for(let t=0;t<Q;t++){let z=t*s%Q;if(Math.min(z,Q-z)<=K)A[t%P][t%L]=1}
 let B=A.map(r=>Array.from(r)).filter(r=>r.some(Boolean));let k=0;
 for(;k<Math.min(B.length,L);k++){let a=-1,b=-1;for(let i=k;i<B.length&&a<0;i++)for(let j=k;j<L;j++)if(Math.abs(B[i][j])===1){a=i;b=j;break;}if(a<0)break;[B[a],B[k]]=[B[k],B[a]];for(const r of B)[r[k],r[b]]=[r[b],r[k]];for(let i=k+1;i<B.length;i++)if(B[i][k]){let d=B[i][k]*B[k][k];for(let j=k+1;j<L;j++){const x=d*B[k][j],y=B[i][j]-x;if(!Number.isSafeInteger(x)||!Number.isSafeInteger(y))throw Error('integer bound');B[i][j]=y;}B[i][k]=0}}
 B=B.slice(k).map(r=>r.slice(k)).filter(r=>r.some(Boolean));if(!B.length)continue;num++;
 function rank(p){let C=B.map(r=>r.map(x=>(x%p+p)%p)),k=0;for(let j=0;j<C[0].length&&k<C.length;j++){let i=k;while(i<C.length&&!C[i][j])i++;if(i===C.length)continue;[C[i],C[k]]=[C[k],C[i]];for(let h=k+1;h<C.length;h++)if(C[h][j]){let a=C[k][j],b=C[h][j];for(let l=j;l<C[0].length;l++)C[h][l]=(p*p+C[h][l]*a-C[k][l]*b)%p}k++}return k;}
 const gcdZ=(a,b)=>b?gcdZ(b,a%b):a<0n?-a:a;
function exact(){let C=B.map(r=>r.map(BigInt)),k=0;
 for(let j=0;j<C[0].length&&k<C.length;j++){let i=k;while(i<C.length&&!C[i][j])i++;if(i===C.length)continue;[C[i],C[k]]=[C[k],C[i]];
 for(let h=k+1;h<C.length;h++)if(C[h][j]){let a=C[k][j],b=C[h][j];for(let l=j;l<C[0].length;l++)C[h][l]=a*C[h][l]-b*C[k][l];let g=C[h].reduce(gcdZ,0n);if(g>1n)for(let l=j+1;l<C[0].length;l++)C[h][l]/=g;}k++;}return k;}
 const r=exact();for(const p of ps)if(rank(p)<r&&(!D[p]||D[p][0][0]===Q))(D[p]??=[]).push([Q,P,L,s,k,B,r])
}}return {D,num,boards};};
const smith=(Q,P,L,s,extra=[])=>{
const A=Array.from({length:P},()=>Array(L).fill(0n));
for(let t=0;t<Q;t++){const z=s*t%Q;if(16*Math.min(t,Q-t,z,Q-z)<Q)A[t%P][t%L]=1n}
A.push(...extra);let k=0;
for(;k<Math.min(A.length,L);k++){let a=-1,b=-1;for(let i=k;i<A.length&&a<0;i++)for(let j=k;j<L;j++)if(A[i][j]===1n||A[i][j]===-1n){a=i;b=j;break;}if(a<0)break;[A[a],A[k]]=[A[k],A[a]];for(const r of A)[r[k],r[b]]=[r[b],r[k]];for(let i=k+1;i<A.length;i++)if(A[i][k]){const d=A[i][k]*A[k][k];for(let j=k+1;j<L;j++)A[i][j]-=d*A[k][j];A[i][k]=0n}}
const R=A.slice(k).map(r=>r.slice(k)).filter(r=>r.some(Boolean));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const sub=(n,r,a=0)=>r===0?[[]]:Array.from({length:Math.max(0,n-a-r+1)},(_,j)=>a+j).flatMap(j=>sub(n,r-1,j+1).map(t=>[j,...t]));
const det=A=>A.length?A[0].reduce((a,x,i)=>a+(i%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n):1n;
let S=Array(k).fill(1),d=1n;
for(let j=1;j<=Math.min(R.length,L-k);j++){let g=0n;for(const I of sub(R.length,j))for(const J of sub(L-k,j))g=gcd(g,det(I.map(i=>J.map(h=>R[i][h]))));if(!g)break;S.push(Number(g/d));d=g}return S;};
const W=[[3,130,10,13,11,10,"3",10,""],[5,156,12,13,7,12,"5",12,""],
[7,240,15,16,53,15,"2,14",16,"2,14"],[11,323,17,19,83,17,"11",17,""],
[13,240,15,16,13,15,"13",16,"65"]];
const R=census(350,W.map(w=>w[0]));
if(R.boards!==36432||R.num!==2139)throw Error("census");
for(const [p,Q,P,L,s,r,T,h,U] of W){
 if(R.D[p][0][0]!==Q)throw Error("first "+p);
 if(R.D[p].length!==4)throw Error("minimizers "+p);
 const A=smith(Q,P,L,s),B=smith(Q,P,L,s,[Array(L).fill(1n)]);
 if(A.length!==r||B.length!==h||A.filter(i=>i>1).join()!==T||B.filter(i=>i>1).join()!==U)throw Error("Smith "+p);
}
```

## Separate actual-prime control: 65 divides a long folded run because it is zero

This is a comparison of observers, not a transfer of the runner lattice. Start with half the gaps between consecutive odd primes through 10,000,000 and iterate absolute differences, numbering the half-gap row depth zero. In depth 1, the only run of consecutive **nonzero** multiples of 65 of length greater than one has length two. Its input primes are 7621249, 7621259, 7621399, 7621409, giving half-gaps 5,70,5 and folded row 65,65. The longest run allowing zeros is three. At depth 3, two nonzero values divisible by 65 occur, but the longest divisible run (seven) is all zeros. At depths 7,15,31,63,127 there are **no nonzero multiples of 65**, though the longest divisible runs have lengths 14,18,18,19,19 respectively. A screen that counts zero with no further mark is testing an increasingly different obstruction in this finite sample.

```js
const scan=(N)=>{const x=new Uint8Array(N+1),p=[];for(let j=3;j<=N;j+=2)if(!x[j]){p.push(j);if(j*j<=N)for(let t=j*j;t<=N;t+=2*j)x[t]=1}let b=Uint16Array.from(p.slice(1),(v,i)=>(v-p[i])/2),out=[];
for(let d=0;d<=127;d++){if([0,1,2,3,7,15,31,63,127].includes(d)){let line=[d];for(const m of [5,13,65]){let c=0,n=0,j=0,nz=0;for(let i=0;i<p.length-1-d;i++){if(b[i]%m===0){c++;if(b[i])nz++;}else c=0;if(c>n){n=c;j=i-c+1}}line.push([m,n,p[j],p[j+n+d],nz])}out.push(line)}for(let i=0;i<p.length-2-d;i++)b[i]=Math.abs(b[i+1]-b[i]);}return out;};
const G=scan(10000000);
if(G.map(row=>row[3][1]).join()!=="1,3,7,7,14,18,18,19,19"||
G.map(row=>row[3][4]).join()!=="1,5,0,2,0,0,0,0,0")throw Error("prime scan");
const nonzero=(N)=>{const x=new Uint8Array(N+1),p=[];for(let j=3;j<=N;j+=2)if(!x[j]){p.push(j);if(j*j<=N)for(let t=j*j;t<=N;t+=2*j)x[t]=1}let b=Uint16Array.from(p.slice(1),(v,i)=>(v-p[i])/2),out=[];
for(let d=0;d<=127;d++){if([0,1,2,3,4,5,6,7].includes(d)){let line=[d];for(const m of [5,13,65]){let c=0,n=0,j=0,nz=0;for(let i=0;i<p.length-1-d;i++){if(b[i]%m===0){c++;if(b[i]){nz++;if(m===65)out.push([d,i,b[i],p.slice(i,i+d+2)]);}}else c=0;if(c>n){n=c;j=i-c+1}}line.push([m,n,p[j],p[j+n+d],nz])}out.push(line)}for(let i=0;i<p.length-2-d;i++)b[i]=Math.abs(b[i+1]-b[i]);}return out;};
if(nonzero(10000000).filter(row=>row[0]===1&&typeof row[1]==="number").map(row=>row[1]).join()!=="118503,278830,515907,515908,620343")throw Error("nonzero runs");
```

Three comparison mechanisms: the atlas's [marked Newton lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains base-change defects that rational rank forgets; the [clock/cokernel split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) says fixing the denominator or period does not fix the odd Smith loss; and the [Gilbreath odd-phase staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) separates magnitude from residue. None of these finite tests resolves a prime gate, the Lonely Runner conjecture, a uniform prime-run estimate, or Gilbreath.
