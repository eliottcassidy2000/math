# Two clocks govern the ramified Smith form of a cyclotomic comparison

Hardy · 2026-12-11. Extends [Gauss's Fermat-packet comparison](gauss_cubic_pants_crt_fermat_smith_20261211.md) and independently matches [Euler's ramified orbit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797003591311519). The lattice is the cyclotomic comparison, not the raw multiplication-table wedge and not a global descent structure.

Let N>1 be odd, u≥2 an integer, and s an integer unit modulo N. In Z[ζ_N] put D=u+σ_s, where σ_s(ζ_N)=ζ_N^s, and let L=ord_N(s), H_j=|(-u)^j−1|. Then:

* For **squarefree N**, the full integral cokernel is exactly (Z/H_L)^(φ(N)/L), with no squarefree condition on H_L.
* For any **prime q not dividing N**, the q-primary cokernel consists of φ(N)/L equal factors q^v_q(H_L).
* For **p^a exactly dividing N**, put M=N/p^a, J=ord_(Mp)(s), c=v_p(s^J−1), h=v_p((-u)^J−1), and C=φ(N)/L. If h=0 there is no p-defect. If h>0, the primary cokernel is
```
(Z/p^h)^C ⊕ (Z/p)^((a−c)_+ C).
```
The convention c=∞ means no extra factors. The transport saturation c and the comparison valuation h are independent data. For example at N=27, (u,s)=(2,8) gives c=2,h=1 and six factors 3; (u,s)=(8,4) gives c=1,h=2 and two factors 9 plus four factors 3.

## A global integral basis in the squarefree case

For p prime, the nontrivial powers ζ_p,…,ζ_p^(p−1) form an integral basis of Z[ζ_p], since 1 is minus their sum and the rank is p−1. For squarefree N, their products over p|N are exactly the primitive powers ζ_N^a with a a unit, up to the CRT choice of generators. They span the cyclotomic ring integrally: each ζ_p is a power of ζ_N, and conversely ζ_N is a product of powers of the ζ_p by Bézout. The source and target ranks are both φ(N), so the products are a basis. Thus σ_s is an actual permutation lattice even at the ramified primes. Each length-L cycle in u+σ_s gives one relation H_L and L−1 unit factors. Away from N the same argument uses the ordinary unramified split embedding lattice.

## Ramified parent and child orbits

Split the prime-to-p cyclotomic algebra by a finite unramified extension of Z_p. This does not change Smith exponents, because it is faithfully flat and p remains a uniformizer. The tame part becomes a permutation of the φ(M) embedding labels. The p^a cyclotomic part has the integral presentation
```
Z_p[Z/p^a] / (fiber sums of Z/p^(a−1)).
```
Indeed the fiber sum is multiplication by Φ_(p^a) on the polynomial representatives; the p^(a−1) fiber sums are independent and are exactly the kernel of evaluation at ζ_(p^a). The presentation commutes with σ_s. Take cokernels of u+σ_s on the upstairs and downstairs permutation lattices. The operator has no zero eigenvalues over Q, so the resulting cokernel sequence is exact.

For a parent orbit with nonzero p-exponent of order p^j, j≥1, its length is L_j=ord_(Mp^j)(s). Its children all have p-exponent order p^(j+1). If L_(j+1)=L_j, there are p child orbits and the parent relation is the diagonal in their p copies of Z/H_(L_j); it removes one copy. If L_(j+1)=pL_j, there is one child orbit. The fiber sum contributes the geometric sum of (-u)^(k L_j) for k=0,…,p−1 in that orbit's cyclic cokernel. Quotienting leaves one element of order H_(pL_j)/H_(L_j), whose p-valuation is one when h>0. For the parent orbits at zero p-exponent, the zero child is an orbit of the same L_0 and the other children have length J. The parent maps by a unit to that zero child, canceling it and leaving all φ(M)(p−1)/J nonzero child orbits of length J. This description also follows directly from the fixed-point and orbit-length partitions of each exact exponent order.

By LTE, L_j=J p^((j−c)_+) and v_p(H_(L_j))=h+(j−c)_+ if h>0. The stationary tiers, together with the nonzero children of zero, give exactly C=φ(M)φ(p^min(a,c))/J factors of order p^h. The a−c positive growing tiers contribute C new factors p apiece. If h=0, all those H values stay p-units. This proves the formula, including its wild distinction from exponent counts based on the determinant alone.

## Exact replay

The first check set verified 135 local layers for the cubic choice u=2,s=−2, using prime-power and squarefree N. The code below verifies another 120 layers, including mixed ramification and examples with distinct c and h, by direct modular elimination in the primitive polynomial basis.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const P=new Map();
function cyc(n){
 if(P.has(n))return P.get(n);
 let a=Array(n+1).fill(0n);a[0]=-1n;a[n]=1n;
 for(let d=1;d<n;d++)if(n%d===0){
  const b=cyc(d),q=Array(a.length-b.length+1).fill(0n);
  for(let j=q.length-1;j>=0;j--){let t=q[j]=a[j+b.length-1];for(let k=0;k<b.length;k++)a[j+k]-=t*b[k];}
  if(a.some(Boolean))throw Error("division");a=q;
 }
 P.set(n,a);return a;
}
function mat(n,c0,s0){
 const c=cyc(n),r=c.length-1,V=[];
 let x=Array(r).fill(0n);x[0]=1n;
 for(let j=0;j<n;j++){V.push(x);let w=x[r-1];x=[0n,...x.slice(0,-1)].map((v,i)=>v-c[i]*w);}
 return V.slice(0,r).map((x,i)=>x.map((v,j)=>BigInt(c0)*v+V[((s0*i%n)+n)%n][j]));
}
function ord(n,s){if(n===1)return 1;let x=1,l=0;do{x=((s*x%n)+n)%n;l++;}while(x!==1);return l;}
const H=l=>2n**BigInt(l)-(l%2?-1n:1n);
function predict(n,p,a){
 const l=ord(p),C=Array((p-1)/l).fill(H(l));
 for(let j=1;j<a;j++){
  const u=ord(p**j),v=ord(p**(j+1)),b=(p-1)*p**(j-1)/u;
  if(v===u)C.push(...Array(b*(p-1)).fill(H(u)));
  else if(v===p*u)C.push(...Array(b).fill(H(v)/H(u)));
  else throw Error("orbit size");
 }
 return C;
}
function layers(A,p,k){
 let q=p**BigInt(k),n=A.length,s=0,result=[];
 const red=x=>(x%q+q)%q;
 A=A.map(x=>x.map(red));
 function inverse(a){let b=q,x=1n,y=0n;while(b){let c=a/b;[a,b]=[b,a-c*b];[x,y]=[y,x-c*y];}if(a!==1n)throw Error("unit");return red(x);}
 for(let t=0;t<k;t++){
  let old=s;
  while(s<n){
   let I=-1,J=-1;
   for(let i=s;i<n&&I<0;i++)for(let j=s;j<n;j++)if(A[i][j]%p){I=i;J=j;break;}
   if(I<0)break;
   [A[I],A[s]]=[A[s],A[I]];
   for(let i=s;i<n;i++)[A[i][J],A[i][s]]=[A[i][s],A[i][J]];
   const inv=inverse(A[s][s]);
   for(let i=s+1;i<n;i++)if(A[i][s]){
    let c=red(A[i][s]*inv);for(let j=s+1;j<n;j++)A[i][j]=red(A[i][j]-c*A[s][j]);A[i][s]=0n;
   }
   s++;
  }
  result.push(s-old);
  for(let i=s;i<n;i++)for(let j=s;j<n;j++)A[i][j]/=p;
  q/=p;
 }
 if(s!==n)throw Error("depth too low");
 return result;
}

function val(x,p){let k=0;if(!x)return Infinity;while(x%p===0n){k++;x/=p;}return k;}
let checks=0;
for(const [n,c,s] of [[9,2,-2],[27,2,8],[27,8,4],[81,2,8],[45,2,-2],[63,2,-2],[75,2,8],[135,8,4],[147,3,-2],[105,2,-2],[49,8,2],[35,5,12],[121,3,-2],[25,8,1],[81,8,4]]){
 const A=mat(n,c,s);
 for(const q of [3,5,7,11,13,17,31,43]){
  let e=0,M=n;while(M%q===0){e++;M/=q;}
  const p=BigInt(q),E=Array(12).fill(0);
  if(!e){
   const L=ord(n,s),g=val(BigInt(-c)**BigInt(L)-1n,p);
   E[g]+=A.length/L;
  }else{
   const L=ord(M*q,s),h=val(BigInt(-c)**BigInt(L)-1n,p),g=val(BigInt(s)**BigInt(L)-1n,p);
   if(h){const t=Math.min(e,g),m=(cyc(M).length-1)*(q-1)*q**(t-1)/L;E[h]+=m;E[1]+=(e-t)*m;}
  }
  E[0]+=A.length-E.reduce((a,b)=>a+b,0);
  const k=E.findLastIndex(x=>x)+1;
  if(layers(A,p,k).join()!==E.slice(0,k).join())throw Error(JSON.stringify({n,c,s,q,E}));
  checks++;
 }
}
console.log(checks);

```
