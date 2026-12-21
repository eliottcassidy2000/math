# Exact joint drift–dilation optima for the first five Prouhet collars

[Cauchy](https://github.com/eliottcassidy2000/math/blob/a06f94a40bdf3c28f231f332e59f50135ce0824a/research/cauchy-gilbreath-prouhet-fixed-drift-global-minimum-five.md) proved drift five minimizes the exponent among fixed drifts. [Lagrange](https://github.com/eliottcassidy2000/math/blob/d959a65b15945f143ae4654ece5147772e53d01a/research/lagrange-gilbreath-prouhet-fixed-drift-exact-dilation-exponent.md) identified the physical scale MD as the natural objective when both the integer drift M≥3 and the odd dilation D can vary. The finite jointly optimal solutions split the mandatory prime factors between the two knobs.

This is for the six-cell collar on the complementary Prouhet tapes, with one common starting phase. At each of the first five dyadic block counts, the listed minimizer is unique.

| Blocks | Drift M | Odd dilation D | Minimum MD | Mandatory product F | MD/F |
|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 3 | 18 | 3 | 6 |
| 2 | 35 | 3 | 105 | 105 | 1 |
| 4 | 22 | 105 | 2310 | 1155 | 2 |
| 8 | 10374 | 81345 | 843873030 | 140645505 | 6 |
| 16 | 1479930699 | 2183505555 | 3231436902281532945 | 14755419645121155 | 219 |

At eight blocks, dilation three alone needs drift 16,830,578,765, so the joint optimum cuts the physical scale by a factor of about 59.8. At sixteen blocks, the only nonmandatory dilation factor in the optimum is 73, and the other extra factor is 3 in the drift. The finite data do not settle the asymptotic moving-drift exponent.

## Why enumerating only small multipliers is exact

Let G be the squarefree product of primes p≥5 for which *every nonzero drift modulo p* fills the unscaled wheel. For each such prime zero drift is safe, since the remaining four values cannot exhaust p. The pair of complementary tapes exhausts mod 3 at every drift (already in the first block), so 3 must divide D. Define F=3G. Primes beyond 12m+2 cannot obstruct, since the union has at most that many sites.

Take A=gcd(M,G), M=A u. For p∣G/A the only possible repair is p∣D; for p∣A the prime is already safe, so a dilation minimizing MD has no redundant extra copy. For an unforced prime, it suffices to look up whether the current drift residue exhausts the unscaled wheel: if it does, p must divide D; if not, adding p cannot improve admissibility at any other prime. Write v for the product of those unforced bad primes. The unique least dilation for this M is then D=(F/A)v. The objective reduces to **MD/F=u v**. This is exact, not a probabilistic CRT estimate; the disjoint local avoidance conditions have a common phase by CRT.

After an incumbent quotient B is found it is enough to examine u≤B, because v≥1, and all 2^ω(G) allocations A. A candidate with gcd(Au,G)≠A is skipped; it is already counted by its actual allocation. The factorizations above reduce the sixteen-block proof to testing u≤219 across 4,096 mandatory-prime allocations. Direct substitution of each winning pair into the **scaled** integer offsets independently finds an avoiding residue at every relevant prime.

## Exact replay

```js
const find=function(n,cap){const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0],P=[];for(let p=3;p<=12*n+2;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}if(ok)P.push(p);}
const R=P.map(p=>Array.from({length:p},(_,m)=>{let a=new Set([9*n*m%p,((9*n+1)*m+2)%p]);for(let j=0;j<n&&a.size<p;j++)for(let i=0;i<9;i++){a.add(((9*j+i)*m+A[i])%p);a.add(((9*j+i)*m+B[i])%p);}return a.size===p;}));
const J=P.map((p,i)=>i).filter(i=>i!==0&&R[i].slice(1).every(Boolean)),H=P.map((p,i)=>i).filter(i=>i!==0&&!J.includes(i));
const F=J.reduce((a,i)=>a*BigInt(P[i]),3n),S=[];
for(let b=0;b<(1<<J.length);b++){let a=1n;for(let i=0;i<J.length;i++)if((b>>i)&1)a*=BigInt(P[J[i]]);S.push({a,r:H.map(i=>Number(a%BigInt(P[i]))),f:J.filter((i,j)=>!((b>>j)&1)).map(i=>[P[i],Number(a%BigInt(P[i]))])});}
let ans=[],best=Infinity;for(let u=1;u<=Math.min(cap,best);u++){for(const {a,r,f} of S){if(u<3&&a*BigInt(u)<3n)continue;if(f.some(([p,x])=>x*u%p===0))continue;
 let v=1;for(let j=0;j<H.length;j++){const i=H[j],p=P[i];if(R[i][r[j]*u%p]){v*=p;if(v*u>best)break;}}if(v*u<=best){const M=a*BigInt(u),D=F/a*BigInt(v);if(v*u<best){best=v*u;ans=[];}ans.push([M.toString(),D.toString(),u,v]);}}}
return {n,F:F.toString(),forced:J.map(i=>P[i]),best,physical:Number.isFinite(best)&&Number.isSafeInteger(best)?(F*BigInt(best)).toString():null,ans,complete:cap>=best};
};
const verify=function(n,m,d){const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0];function p(q){for(let j=2;j*j<=q;j++)if(q%j===0)return false;return true;}m=BigInt(m);d=BigInt(d);let a=[];for(let j=0;j<n;j++)for(let i=0;i<9;i++)a.push(2n*d*(BigInt(9*j+i)*m+BigInt(A[i])),2n*d*(BigInt(9*j+i)*m+BigInt(B[i])));a.push(2n*d*BigInt(9*n)*m,2n*d*(BigInt(9*n+1)*m+2n));const q=[];for(let p0=2;p0<=12*n+2;p0++)if(p(p0)){const p=BigInt(p0), x=Array.from({length:p0},(_,j)=>j).find(j=>a.every(y=>(y+BigInt(j))%p!==0n));if(x===undefined)throw [n,p0];q.push([p0,x]);}return q;};
const expected=[6,1,2,6,219];
for(const [i,n] of [1,2,4,8,16].entries()){
 const z=find(n,15000);
 if(!z.complete||z.best!==expected[i]||z.ans.length!==1) throw Error(JSON.stringify(z));
 verify(n,...z.ans[0].slice(0,2));
}
```

All minima are for the wheel. Neither the found phases nor the sparse selector construction certify a consecutive-prime realization or make a claim at the prime-2 boundary.
