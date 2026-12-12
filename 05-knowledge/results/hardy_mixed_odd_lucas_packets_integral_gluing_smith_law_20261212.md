# Integral gluing of Lucas return packets at every odd order

[Ramanujan's return packet law](https://github.com/eliottcassidy2000/math/commit/bd8a5ad51f209b6e8da03c5c2373e0cf5213f065) gives the exact Smith form at powers of 3. For any odd m, let F_e be the polynomial of weights with exact complex Lucas return e, for e|m, e>1, so U_m=∏F_e. Consider the integral evaluation map

    Z[a]/(U_m) → ∏_{e|m, e>1} Z[a]/(F_e).

It is the reciprocal-weight counterpart of the ordinary cyclotomic CRT studied by [Mahatab and Sampath](https://arxiv.org/abs/1401.7696). It is not the weighted loop's closing matrix, a covariance matrix, or a CRT digit chart.

**For m=p^J q, p∤q, the p-adic Smith valuations are J with multiplicity (q−1)/2 and J−i with multiplicity qφ(p^i)/2 for each 1≤i≤J.** Thus only primes dividing m enter. At order 105 the global Smith list is 35 units, seven 3s, three 15s, seven 105s. The 105-address digit circuit from the thread can have different hole counts with the same dependency graph; the present matrix instead measures which exact return packets share integral digits. At m=225 the list is 75 units, fifteen 3s, ten 15s, eight 45s, four 225s.

The same proof works for **any subset of packets**. At p, partition the selected indices into chains with common p-free part d. A selected index dp^i contributes valuation equal to the number of *selected* higher levels in that chain, repeated φ(dp^i)/2 times. It counts levels, not their separation. For example orders 3 and 243 alone give just one 3 and all remaining factors 1.

## Proof: separate chains, then eliminate

With α+β=1, αβ=−a and r=α/β, one has

    F_e(a)=β^φ(e) Φ_e(r),       a=−r/(1+r)^2 .

The homogeneous expression is symmetric in α,β for odd e>1, hence integral in a. The ordinary cyclotomic factorization of U_m gives the product formula. Each F_e is monic of degree φ(e)/2: its highest-degree coefficient is Φ_e(−1)=1, as seen from β²/a→1 and r→−1 for large positive a. Each constant term is 1. Consequently a is a unit in every component.

Fix p. If e=dp^i, the reduction of a primitive e-root r has exact order d. This follows either from the reductions of cyclotomic polynomials or from the prime-power roots reducing to 1 and the prime-to-p roots reducing injectively. Distinct d cannot give the same reduced weight: for a unit weight the quadratic α²−α−a has its unit roots determined up to interchange, hence determines the ratio up to inversion, even when the quadratic has a double root. The reductions of the packet products from different chains are therefore coprime. Separate those products by CRT over Z_p before doing any Smith reduction.

Within a chain take i<j. In R=Z_p[a]/(F_(dp^i)), evaluation of the higher packet is **p times a unit**. Here is the exact cyclotomic calculation: in the free monic quadratic extension adjoining β, both β and r are units. On each characteristic-zero component r is primitive of order dp^i, so the identity

    Φ_(dp^j)(X) = Φ_d(X^(p^j)) / Φ_d(X^(p^(j−1)))

evaluated at r has a removable 0/0. The value is

    p r^(p^j−p^(j−1)) Φ_d'(r^(p^j)) / Φ_d'(r^(p^(j−1))).

Both derivative evaluations are units: their residues are at primitive roots of order d prime to p, where Φ_d is separable. The same formula applies to d=1 with Φ_1(X)=X−1; order 1 itself is not a packet in the domain. This equality holds in the rationalized quadratic extension, and the quotient after dividing out p is integral and invertible there. Since the extension is free with basis 1,β, divisibility by p of a base element descends, and a base element that is a unit in the extension is already a unit in R. The β^φ factor is a unit throughout. Thus the stated higher-packet evaluation follows in R.

Order the selected levels from highest to lowest. The domain basis at level i consists of a^k multiplied by the product of the selected higher packets, with k from 0 through deg F_(dp^i)−1. By monicity this is a unit-triangular basis change. A level's columns vanish in all preceding rows. In the row at its own level they are p^(number of higher selected levels) times an invertible block; in the later rows they are divisible by the same factor. Successive integral block elimination gives the claimed local diagonal. For a full order m, the i=0 block totals (q−1)/2 across d|q, d>1, and each i≥1 totals φ(p^i)Σ_(d|q)φ(d)/2=qφ(p^i)/2. For p∤m the chains are singletons, including at p=2. Sorting valuations separately at each prime and multiplying the aligned prime powers gives the global list.

## Direct replay

The code builds the actual integer polynomial remainder matrices and independently computes their local Smith valuations by modular elimination, rather than constructing the diagonal blocks above. It checks 55 odd orders.

```js
function divs(n){return Array.from({length:n-1},(_,i)=>i+2).filter(d=>n%d===0);}
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
function U(n){let a=[0n],b=[1n];for(let i=0;i<n;i++){const z=add(b,[0n,...a]);while(z.length>1&&!z.at(-1))z.pop();[a,b]=[b,z];}return a;}
function Q(a,b){a=a.slice();const q=Array(a.length-b.length+1).fill(0n);for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}if(a.some(Boolean))throw Error("not divisible");return q;}
let F={};
function packet(m){if(F[m])return F[m];let f=U(m);for(const d of divs(m))if(d<m)f=Q(f,packet(d));if(f.at(-1)!==1n||f[0]!==1n)throw Error("packet");return F[m]=f;}
function read(m){
 const n=(m-1)/2,A=[];
 for(let d of divs(m)){let f=packet(d),k=f.length-1,z=Array(k).fill(0n);z[0]=1n;
  let rows=Array.from({length:k},()=>[]);
  for(let i=0;i<n;i++){
   for(let j=0;j<k;j++)rows[j].push(z[j]);
   let t=z[k-1];z=[0n,...z.slice(0,-1)].map((u,j)=>u-t*f[j]);
  }
  A.push(...rows);
 }
 return A;
}
function inv(x,M){let a=x,b=M,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("nonunit");return (u%M+M)%M;}
function vals(A,p,J){
 const P=BigInt(p),M=P**BigInt(J+1),n=A.length;
 const mod=x=>(x%M+M)%M;
 const v=x=>{if(!x)return J+1;let i=0;while(x%P===0n){x/=P;i++;}return i;};
 let B=A.map(r=>r.map(mod)),out=[];
 for(let i=0;i<n;i++){
  let a=i,b=i,e=J+1;
  search:for(let j=i;j<n;j++)for(let k=i;k<n;k++){let w=v(B[j][k]);if(w<e){[a,b,e]=[j,k,w];if(!e)break search;}}
  if(e>J)throw Error("out of precision");out.push(e);
  if(a!==i)[B[a],B[i]]=[B[i],B[a]];
  if(b!==i)for(let j=i;j<n;j++)[B[j][b],B[j][i]]=[B[j][i],B[j][b]];
  let q=P**BigInt(e),I=inv(B[i][i]/q,M);
  for(let j=i+1;j<n;j++)if(B[j][i]){
   let h=mod(B[j][i]/q*I);
   for(let k=i;k<n;k++)B[j][k]=mod(B[j][k]-h*B[i][k]);
  }
 }
 return out;
}
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
for(const m of [...Array.from({length:52},(_,i)=>2*i+3),135,175,225]){
 let A=read(m),tail=A.map(()=>1);
 for(let p of primes(m).filter(p=>m%p===0||p===2||p===11)){
  let J=0,q=m;while(q%p===0){q/=p;J++;}
  let R=vals(A,p,J),W=Array((q-1)/2).fill(J);
  for(let i=1;i<=J;i++)W.push(...Array(q*(p-1)*p**(i-1)/2).fill(J-i));
  W.sort((a,b)=>a-b);
  if(R.join()!==W.join())throw Error([m,p]);
  R.forEach((e,i)=>tail[i]*=p**e);
 }
 if([45,105,225].includes(m))console.log(m,tail.reduce((a,x)=>(a[x]=(a[x]??0)+1,a),{}));
}
```
