# A Gram determinant excludes the first integral four-hole octic width

No frozen minimum-sign packet with four missing singleton blocks cancels degree eight at width 524,288. The dyadic lower bound rises to 1,048,576. This is not a statement about consecutive-prime realization.

[The binomial-lattice sieve](https://github.com/eliottcassidy2000/math/blob/dbdd3568c8b845af3f2090e579a9edac54938748/research/gilbreath-four-hole-octic-all-shape-binomial-lattice.md) leaves three shapes at 524,288. It sees signed integer combinations of flips. The physical question is stricter: the coefficients are indicators of a set of distinct pair slots. The first two power moments rule out two shapes, and a Gram determinant rules out the last.

## Exact certificate

Write (P=8b). Holes are (a,a+x,a+z,a+x+z), with signs (+,-,-,+). The unmodified bank is the pair stencil (Q(X)=(1-X)^3(X^4-1)), shifted by (X^{8j}) at pair index (j). Modulo ((X-1)^9), write (y=X^8-1). The background coefficients of (Qy^k) are (inom{b}{k+1}), even for the relevant (k=0,ldots,4). A full-pair flip changes an even multiple of the same basis. Therefore the hole/partner correction alone must belong to the lattice spanned by (2Q,2Qy,ldots,2Qy^4). Shifting by (X^8) preserves this lattice invertibly in the truncated ring, so translation need only be checked at (amod2). This uses (4mid xz) and the prior support fence (8xzle b+2z).

For the remaining charts, solve the centered moment equations for ((r,S,Q_2,U,V)=(sum 1,sum j,sum j^2,sum j^3,sum j^4)) of the flipped slots. The first gate uses the smallest/largest possible distinct-index sums and (S^2le rQ_2le r(b-1)S). The final gate is
[
\det\begin{pmatrix}r&S&Q_2\\S&Q_2&U\\Q_2&U&V\end{pmatrix}\ge0,
]
because this is the Gram matrix of (1,j,j^2) over the flipped slots. Among the eight integral charts, only the two ((16,320)) charts survive the first gate, with 29,335 translations each. The determinant is strictly negative on every one of those translations. No sign subset enumeration is needed.

This is compatible with the eventual integral-jet construction for ((32,192)): the Gram constraint is width-dependent. Integral coordinates can describe a signed measure long before they can describe the moments of a set.

## Exact replay (Node.js)

```js
function leaves(b){
const C=[0n,0n,0n,-1n],D=[0n,0n,2n,1n],q=[0n,0n,0n,0n,-4n,-6n,-4n,-1n,0n];
function conv(a,b){let c=Array(9).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<9;j++)c[i+j]+=a[i]*b[j];return c}
function bin(n,k){if(k<0)return 0n;let v=1n;for(let j=0;j<k;j++)v=v*(BigInt(n)-BigInt(j))/BigInt(j+1);return v}
const y=Array.from({length:9},(_,i)=>i?bin(8,i):0n),p=[q];while(p.length<5)p.push(conv(p.at(-1),y));
function test(H){if(H.slice(0,4).some(Boolean))return false;for(let k=0;k<5;k++){const v=H[k+4],d=p[k][k+4];if(v%(2n*d))return false;const a=v/d;for(let j=k+4;j<9;j++)H[j]-=a*p[k][j]}return true}
let matches=[],tested=0;
for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=Math.floor(b/(8*x-2));z++){if(x*z%4)continue;
for(let e=0;e<2;e++){
const Z=[e,e+x,e+z,e+x+z],L=Z.map(i=>i^1).filter(i=>!Z.includes(i)),f=Array(9).fill(0n);
function add(A,i,c,k){for(let j=2;j<9;j++)A[j]+=c*bin(4*i,j-k)}
for(let h=0;h<4;h++){const i=Z[h],d=h===0||h===3?1n:-1n;add(f,i,2n*d,2);add(f,i,d+BigInt(i%2?1:-1),3)}
for(let mask=0;mask<1<<L.length;mask++){if(mask.toString(2).replaceAll('0','').length!==L.length/2)continue;const H=f.slice();for(let j=0;j<L.length;j++){const i=L[j],l=mask>>j&1?1:-1;add(H,i,BigInt((i%2?1:-1)-l),3)}tested++;if(test(H))matches.push([x,z,e,mask])}
}}
return {b,tested,matches};
}
function physical(b0,matches){
 const b=BigInt(b0),N=b*(b-1n)/2n;
 return matches.map(([xx,zz,ee,mask])=>{
 const x=BigInt(xx),z=BigInt(zz),ct=[0,0,0];
 for(let a=BigInt(ee);a<2n*b-x-z;a+=2n){
 const Z=[a,a+x,a+z,a+x+z],E=[...new Set(Z.map(i=>i/2n))],L=Z.map(i=>i^1n).filter(i=>!Z.includes(i)),n=b-BigInt(E.length),q=-2n*a-x-z,c=i=>2n*i+q;
 const ell=k=>L.reduce((t,i,j)=>t+(mask>>j&1?1n:-1n)*c(i)**BigInt(k),0n);
 const A=k=>Z.reduce((t,i,j)=>t+([0,3].includes(j)?1n:-1n)*c(i)**BigInt(k),0n);
 const P=Array.from({length:5},(_,m)=>Array.from({length:m+1},(_,i)=>{const j=BigInt(i),k=BigInt(m+1);let bc=1n;for(let f=1n;f<=j;f++)bc=bc*(k+1n-f)/f;return bc*4n**j*((q+2n)**(k-j)-q**(k-j));}));
 const tot=[n,N,b*(b-1n)*(2n*b-1n)/6n,N*N,(b-1n)*b*(2n*b-1n)*(3n*b*b-3n*b-1n)/30n].map((w,k)=>k?w-E.reduce((s,j)=>s+j**BigInt(k),0n):w);
 const last=8n*A(6)+5n*A(4)-2n*x*z;if(last%12n)continue;
 const target=[16n*x*z,0n,A(4)+2n*x*z,0n,last/12n],M=[];
 for(let k=0;k<5;k++){const p=P[k];const v=p.reduce((s,t,j)=>s+t*(tot[j]-2n*(M[j]??0n)),ell(k+1)-target[k]);if(v%(2n*p[k]))break;M.push(v/(2n*p[k]));}
 if(M.length<5)continue;
 const [r,S,Q,U,V]=M;
 if(r<0n||r>n||S<r*(r-1n)/2n||S>r*(2n*b-r-1n)/2n||Q*r<S*S||Q>(b-1n)*S)continue;ct[0]++;
 if(r*Q*V+2n*S*Q*U-Q**3n-r*U*U-S*S*V<0n)continue;ct[1]++;
 const D=b-1n;
 if((D*S-Q)*(D*U-V)<(D*Q-U)**2n||D*U<V)continue;ct[2]++;
 }
 return [xx,zz,ee,mask,...ct];
 });
}
const q=leaves(65536);
if(q.tested!==202102 || q.matches.length!==8) throw Error("lattice");
const t=physical(65536,q.matches);
console.log(t);
if(t.reduce((s,a)=>s+a[4],0)!==58670 || t.some(a=>a[5]))
 throw Error("physical");
```
