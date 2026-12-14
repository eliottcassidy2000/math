# A four-torsion inner disk band and its dyadic Pell obstruction

Start from the [inner-contact Schur law](https://github.com/eliottcassidy2000/math/blob/3f0270fc57330d2ddc7f07fdb79b56c78fa0b05d/research/fermat_gilbreath_pascal_disk_inner_contact_schur_20261214.md). Put p=2q, q dyadic, and D=R²−5q². Here D may at first be treated as an independent integer cutoff, before insisting that R be an integer. For all dyadic q≥1024 the entire early region 1≤D≤24q has the following Schur Smith factors (omit zeros; the original disk also has p unit factors).

| Interval starts at D | Positive Schur factors |
|---|---|
| 1 | 2 |
| 2q+2 | 1,1 |
| 4q+2 | 2,2 |
| 4q+5 | 1,1 |
| 8q+6 | 1,1,1,1 |
| 10q+6 | 1,1,2,2 |
| 12q+18 | 1,1,1,1 |
| 16q+21 | 1,1,1,1,4 |
| 16q+38 | 1,1,1,1,1,1 |
| 20q+26 | 1,1,1,1,1,1,1,1 |
| 22q+26 | 1,1,1,1,1,1,2,2 |

## Exact scale-independent verification

An upper contact (p+k,q+j) needs k&j=0 and D>(4k+2j)q+k²+j². Here j≤11, k≤5. The contribution of that column to the inverse K_q at y=q−1−u is nonzero exactly when u is a submask of j, with sign (−1)^(popcount(j)−popcount(u)); this follows digitwise from the 2×2 tensor inverse. Its lower partner column l must be a submask of u, and is included exactly when D>(4l−2(u+1))q+l²+(u+1)². Add this sign to both symmetric entries (k,l) and (l,k). The upper-upper inverse term vanishes because the two small upper indices cannot have OR q−1.

This gives the identical small integer presentation at every scale. Every contact threshold is slope times q plus a constant between 0 and 265. For q≥1024 their order agrees with lexicographic order of slope and constant, including all ties and the two ends of this band. The code performs integer Smith elimination at every possible change, not a rank guess at several primes. Its replay at q=8192 is redundant.

## The 4 band and integer-radius exclusion through a large scale

The short 4 band asks for R²=5q²+16q+c, 21≤c≤37. For q≥1024, testing squares mod 64 leaves exactly c=25,33,36. For c=25, factoring (R−5)(R+5)=q(5q+16) forces R≡±5 mod 8q: the two even factors differ by 10, one has valuation 1, and v₂(q(5q+16))=v₂(q)+4. This is impossible at R≈√5 q. For c=36, divide R by 2, factor at ±3 in the same way and obtain R≡±6 mod 4q, again impossible.

The remaining c=33 is precisely the Pell-type equation (5q+8)²−5R²=−101 with q=2^n. The 25-prime replay leaves **only n≡−1 mod 8,288,280**. Thus this inner factor 4 cannot occur at any integer radius for 10≤n<8,288,279. This is a necessary congruence, not a proof of impossibility at larger scales. In fact n=−1 is a genuine **rational** solution: q=1/2 and R=13/2, with 5q²+16q+33=169/4. Every modular test at odd primes that only depends on the multiplicative clock of 2 must keep that formal phase. The exact factorization (2R−13)(2R+13)=(2q−1)(10q+37) records why that ghost phase uses a Mersenne address at exponent n+1. It is not a claim that Zsigmondy excludes its positive lifts.

This is a Smith law for a geometric Pascal cutoff, and a dyadic Diophantine restriction on a single torsion band. It does not determine prime sign XOR or solve Gilbreath.

```js
const pc=x=>{let d=0;for(;x;x&=x-1)d++;return d;};
function matrix(q,D){
 const J=Math.ceil(D/(2*q)), P=2**Math.ceil(Math.log2(Math.max(2,J+1)));
 if(P>q/2)throw Error("band");
 const B=Array.from({length:P},()=>Array(P).fill(0));
 for(let k=0;k<P;k++)for(let j=0;j<J;j++){
  if((k&j)||D<=(4*k+2*j)*q+k*k+j*j)continue;
  for(let u=j;;u=(u-1)&j){
    for(let l=u;;l=(l-1)&u){
     if(D>(4*l-2*(u+1))*q+l*l+(u+1)**2){
      const s=(pc(j)-pc(u))%2?-1:1;B[k][l]+=s;B[l][k]+=s;
     }
     if(!l)break;
    }
    if(!u)break;
  }
 }
 return B;
}
function rank(B,p){
 B=B.map(row=>row.map(x=>(x%p+p)%p));
 let r=0,n=B.length;
 for(let j=0;j<n;j++){
 const k=B.findIndex((row,i)=>i>=r&&row[j]);if(k<0)continue;[B[k],B[r]]=[B[r],B[k]];
 for(let i=r+1;i<n;i++)if(B[i][j]){
  let a=B[r][j],b=B[i][j];for(let l=j;l<n;l++)B[i][l]=(a*B[i][l]-b*B[r][l]+p*p)%p;
 }
 r++;
 }return r;
}
function smith(B){
 const A=B.map(r=>r.map(BigInt)),n=A.length,F=[];
 for(let t=0;t<n;t++){
  let i=t,j=t;while(i<n){j=t;while(j<n&&!A[i][j])j++;if(j<n)break;i++;}
  if(i===n)break;
  [A[i],A[t]]=[A[t],A[i]];for(let r=0;r<n;r++)[A[r][j],A[r][t]]=[A[r][t],A[r][j]];
  for(;;){
   let found=false;
   for(let r=t+1;r<n;r++)if(A[r][t]){
    let q=A[r][t]/A[t][t];for(let s=t;s<n;s++)A[r][s]-=q*A[t][s];
    if(A[r][t])[A[r],A[t]]=[A[t],A[r]];
    found=true;break;
   }
   if(found)continue;
   for(let s=t+1;s<n;s++)if(A[t][s]){
    let q=A[t][s]/A[t][t];for(let r=t;r<n;r++)A[r][s]-=q*A[r][t];
    if(A[t][s])for(let r=t;r<n;r++)[A[r][s],A[r][t]]=[A[r][t],A[r][s]];
    found=true;break;
   }
   if(found)continue;
   for(let r=t+1;r<n&&!found;r++)for(let s=t+1;s<n;s++)if(A[r][s]%A[t][t]){
    for(let l=t;l<n;l++)A[t][l]+=A[r][l];found=true;break;
   }
   if(!found)break;
  }
  F.push(Number(A[t][t]>0n?A[t][t]:-A[t][t]));
 }
 return F;
}
function events(q,L){
 let J=L+3,E=new Set([1]);
 for(let k=0;k<J;k++)for(let j=0;j<J;j++){
  if(!(k&j)){const d=(4*k+2*j)*q+k*k+j*j+1;if(d>0&&d<=L*q)E.add(d);}
  if((k&j)===k){const d=(4*k-2*(j+1))*q+k*k+(j+1)**2+1;if(d>0&&d<=L*q)E.add(d);}
 }
 return [...E].sort((a,b)=>a-b);
}
for(let q of [1024,8192]){
 const first=new Map;let prev="";
 for(const d of events(q,24)){
  const v=smith(matrix(q,d)).join();
  if(prev!==v)text([q,Math.floor(d/q),d%q,v]);prev=v;
 }
}
function pr(P){return Array.from({length:P-1},(_,i)=>i+2).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;});}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const c of [33]){
 let A=[0],L=1;const reject=[];
 for(const p of [3,5,7,11,13,17,19,23,29,31,37,43,47,53,61,67,79,89,131,139,199,277,313,599,967]){
  let o=1,pow=2;while(pow!==1){pow=2*pow%p;o++;}
  const rep=o/gcd(o,L),N=L*rep;
  if(N>1e7||A.length*rep>1e7)continue;
  const S=new Set(Array.from({length:p},(_,i)=>i*i%p)),T=[];
  for(let j=0,q=1;j<o;j++,q=q*2%p)T.push(S.has((5*q*q+16*q+c)%p));
  const B=[];for(const x of A)for(let x1=x;x1<N;x1+=L)if(T[x1%o])B.push(x1);
  if(B.length===A.length&&N===L)continue;
  A=B;L=N;reject.push([p,o,L,A.length]);
  if(A.length===0)break;
 }
 if(L!==8288280||A.join()!=="8288279")throw Error("period"); text({L,first:A[0]});
}
```
