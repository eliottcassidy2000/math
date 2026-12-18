# Exact unrestricted all-cut horizons for five through ten ports

Each optimal continuous horizon below is an isolated zero of one explicit determinant, with a matching positive extremal clock and an unrestricted lower certificate. The starting point is the [finite moment polytope theorem](https://github.com/eliottcassidy2000/math/blob/bc95d3ed52acf6a70cc026479978943f9e9ff908/research/hardy-artin-all-cut-exact-finite-moment-polytope.md), which reduces the whole continuous simplex, not just lattice or chosen orbit supports, to a finite candidate list.

| Ports | Minimum phase horizon, approximately | Contact orbits (positive-port count, full turns) |
| ---: | ---: | :--- |
| 5 | 12.282938525514055846 | (5,1), (2,0), (4,0), (3,0) |
| 6 | 15.004036656336197210 | (6,2), (5,0), (4,0), (6,1), (3,0) |
| 7 | 17.462150428030597495 | (7,1), (5,0), (6,0), (4,0), (7,2), (3,0) |
| 8 | 19.538693674963475498 | (7,0), (4,0), (6,0), (8,3), (8,2), (8,1), (5,0) |
| 9 | 20.416016752982621675 | (5,0), (4,0), (9,0), (9,2), (9,1), (7,0), (9,3), (6,0) |
| 10 | 23.019080348510299184 | (8,0), (4,0), (10,2), (7,0), (6,0), (10,1), (10,0), (5,0), (10,3) |

For each n, the exact definition is the root in the replay's open interval (endpoints scaled by 10^24). Every interval has length <10^−20. No arithmetic divisor conclusion is claimed.

## Why the determinant is the global threshold

For candidate (k,l), the common residue among its k positive ports is b=(T−2πl)/k; assign its full turns to one of those ports and symmetrize. Its moment row has real and imaginary parts of the size-j cut character after rotation by −T/2, for j<n/2, followed by the real middle size if n is even. It has n−1 coordinates; complementary pairs recover all the other cuts. The actual score on a cube or simplex is not needed here: the finite-polytope theorem says every averaged moment law is a convex combination of these rows.

Let K(T) be the square matrix of those rows for the n−1 contact orbits listed above, in the stated order. The signs at the two rational endpoints are opposite, and the derivative bound in the replay proves a single simple root τ. At τ, rank K=n−2 by a nonzero cofactor. Its specified cofactor column is a left null vector with all entries strictly of one sign. Normalize their absolute values to sum one. This gives a positive clock at τ, with the exact orbit masses determined by that column.

For lower exclusion consider the specified cofactor row d(T). It annihilates every listed row except its own, where its value equals det K(T). Orient d by the sign of det K at the left endpoint. The replay checks that every unlisted row has strictly positive signed value throughout the isolating interval. On the left side of τ the omitted listed row also has strictly positive value. The remaining n−2 rows are linearly independent by their nonzero minor, so their convex hull cannot contain zero. Hence no exact clock exists anywhere immediately to the left of τ. Nor can one exist farther below: padding any lower clock to a horizon in that open infeasible interval would preserve every zero by multiplying the corresponding named character by a fixed phase. This establishes global optimality, without assuming an isolated minimum across all configurations in advance.

At τ the stated weights are unique among representations using the finite candidate rows. The argument here does not classify arbitrary continuous optimizing supports or their named, nonsymmetric weights.

## Integer replay and error enclosures

Angles <32 and fixed-point scale 10^70 use the same Machin and Taylor bounds as the finite-polytope replay. Entry errors are <10^−54; normalized determinant errors are <10^−44 by multilinear expansion, including when a contact row is replaced by an unlisted row. None of the rational intervals crosses a change of the candidate list. Each normalized matrix entry is a convex-weighted sum of cosines or sines of h(T−2πl)/k−T/2, where h≤k. Thus it and its first two T derivatives have absolute value ≤1. For matrices of order at most 9, first and second derivatives of every determinant and cofactor have magnitude <10^8 by the Leibniz rule. The checked signed derivative at the midpoint uses a centered secant of step 10^−27; interpolation and evaluation errors are <10^−15 there, and motion across the interval adds <10^−12. The derivative margin >10^−8 proves strict monotonicity. The same 10^−12 motion bound handles the cofactors and row-substitution determinants, whose signs also exceed 10^−8. Endpoint determinant signs are checked with margin 10^−30.

```js
const Q=10n**70n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>32n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=220;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}


function at(k){let w=BigInt(k),pw=w,s=0n;for(let i=0;i<120;i++){s+=(i%2?-1n:1n)*(Q/(BigInt(2*i+1)*pw));pw*=w*w;}return s;}
const pi=16n*at(5)-4n*at(239);
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
function table(T,n){
 const m=new Map();
 for(let l=0;BigInt(l)*2n*pi<=T;l++)for(let k=1;k<=n;k++){
  const b=(T-BigInt(l)*2n*pi)/BigInt(k);
  if(b>2n*pi)continue;
  const w=[Q];
  for(let j=1;j<=n/2;j++){
   let x=0n,y=0n;
   for(let h=0;h<=j;h++){const f=C(k,h)*C(n-k,j-h),a=BigInt(h)*b-T/2n;if(f){x+=f*sc(a,false);y+=f*sc(a,true);}}
   w.push(x/C(n,j));if(j*2<n)w.push(y/C(n,j));
  }
  m.set(10*k+l,w);
 }
 return m;
}
function det(mat){
 const a=mat.map(r=>r.slice()),n=a.length;let prev=1n,sign=1n;
 for(let i=0;i<n-1;i++){
  let j=i;while(j<n&&a[j][i]===0n)j++;
  if(j===n)return 0n;
  if(i!==j){[a[i],a[j]]=[a[j],a[i]];sign=-sign;}
  const p=a[i][i];
  for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)a[j][k]=(p*a[j][k]-a[j][i]*a[i][k])/prev;
  prev=p;
 }
 return sign*a[n-1][n-1];
}
const replace=(M,j,b)=>M.map((row,i)=>row.map((a,k)=>j===k?b[i]:a));
const info=[
 [51,20,40,30], [62,50,40,61,30], [71,50,60,40,72,30],
 [70,40,60,83,82,81,50], [50,40,90,92,91,70,93,60],
 [80,40,102,70,60,101,100,50,103]
];

const co=(A,i,j)=>(i+j)%2?-minor(A,i,j):minor(A,i,j);
const minor=(A,i,j)=>det(A.filter((_,a)=>a!==i).map(row=>row.filter((_,b)=>b!==j)));
const q10=k=>Q/10n**BigInt(k);

const rows=[
 [5,"12282938525514055846436178","12282938525514055846443285", 2,3],
 [6,"15004036656336197210443117","15004036656336197210450223", 2,2],
 [7,"17462150428030597495094866","17462150428030597495101973", 1,5],
 [8,"19538693674963475497570186","19538693674963475497577293", 2,4],
 [9,"20416016752982621675307939","20416016752982621675315045", 7,7],
 [10,"23019080348510299183864447","23019080348510299183869777", 3,6]
];
const sgn=x=>x<0n?-1n:1n;
const min=(a,b)=>a<b?a:b;
function ck(x,k){if(!x)throw Error(k);}
for(const [n,ls,hs,i,j] of rows){
 const S=info[n-5],m=n-1;
 const A=T=>{const t=table(T,n);return S.map(i=>t.get(i).slice(1));};
 const f=T=>det(A(T)),L=BigInt(ls)*q10(24),H=BigInt(hs)*q10(24),T=(L+H)/2n;
 const low=f(L),high=f(H),s=sgn(low),scale=Q**BigInt(m);
 ck(H-L<q10(20)&&low*high<0n&&min(abs(low),abs(high))>scale/10n**30n,"root "+n);
 const h=q10(27),df=(f(T+h)-f(T-h))*Q/(2n*h);
 ck(-s*df>scale/10n**8n,"derivative "+n);
 const K=A(T),d=K.map((_,k)=>co(K,i,k)),w=K.map((_,k)=>co(K,k,j)),sw=sgn(w[0]);
 ck(w.every(x=>sw*x>scale/Q/10n**8n),"weights "+n);
 const Kother=[...table(T,n)].filter(([a])=>!S.includes(a));
 for(const [a,v] of Kother)ck(s*d.reduce((z,x,k)=>z+x*v[k+1],0n)>scale/10n**8n,"separator "+n+" "+a);
 console.log({n,L:ls,H:hs,derivative:Number(df*10n**12n/scale)/1e12,weight:w.map(x=>Number(x*10n**10n/w.reduce((s,y)=>s+y,0n))/1e10)});
}
```
