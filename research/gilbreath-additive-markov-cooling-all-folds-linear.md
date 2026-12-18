# Additive Markov cooling at every depth in linear time

[Euler's transfer for general nearest-neighbor weights](https://github.com/eliottcassidy2000/math/blob/6caff06905eebdf25ed173b0cbe9c8f60d2361d0/research/gilbreath-markov-weighted-pascal-fold.md) keeps a syndrome register near dyadic depth. A symmetric binary chain, even a nonstationary one, can discard that register at **every** depth by using the right coordinates. The same method handles additive walks on every prime field. This models supplied synthetic heights; no Markov assumption about actual prime gaps is made.

Let X_(i+1)=X_i+Y_i over F_p, where the increments Y_i are independent, with arbitrary position-dependent distributions, independent of the initial value. The event Δ^D X=0 for D≥1 is precisely Δ^(D−1)Y=0; there is no remaining initial-state condition. For p=2, this covers every chain with step-i transition [[u_i,1−u_i],[1−u_i,u_i]], regardless of the initial law. In particular the [independent-site Pascal recursion](https://github.com/eliottcassidy2000/math/blob/0a1884d1a7c87e0fe30255544552907e2e0ab88b/research/gilbreath-fixed-parity-biased-handoff-linear-pascal-recursion.md) applied to the increments evaluates the exact probability in O(L) operations for **all** binary depths, rather than only near dyadic depths. It need not hold for nonsymmetric binary transitions because their increments can depend on the starting bit.

## Prime-field recursion

For an independent increment row of length n, the event of dying by fold k=D−1 is trivial if k≥n and demands all zeros if k=0. Otherwise take a power P of p with P≥k minimal. The admissible words extend uniquely from their first k values, periodically with period P since Δ^P is the shift by P minus identity. Fold site weights by residue modulo P, using weight one at unoccupied positions. On the full period use the first k Pascal columns.

At P=pH, write k=qH+r, 0≤r<H. Split indices as aH+i. Lucas factorization of the Pascal matrix shows that the allowed symbols at (a,i) have the form
```
Σ_{b=0}^q binom(a,b) T_b(i).
```
Here the q completed coefficient rows T_0,…,T_(q−1) are unconstrained, and T_q belongs to the H-site Pascal code of degree r (including the all-zero code at r=0). For each i and each fixed value T_q(i), sum independently over the q earlier symbols, weighted by the p physical residues (a,i). The resulting H-site weight table is evaluated recursively at degree r. Terminal code of full degree uses the product of individual total weights; terminal degree zero uses only the zero entry at each site. At fixed p the work per level is O_p(P) and the widths decrease by factor p, so total arithmetic time is O_p(L). Nothing assumes the initial state is fair.

## Closed dyadic probability for the original chain

At depth D=P=2^h, a period begins and ends at the same bit iff its binary increment labels have even total. The observed increment symbols must be constant on each position class j modulo P. Write A_j and B_j for the probabilities that all observed increments in class j are zero or one, respectively, each equal to one when that class is empty. For L>P the exact probability is
```
( product_j(A_j+B_j) + product_j(A_j−B_j) ) / 2.
```
For homogeneous u, these weights are u^(m_j),(1−u)^(m_j), with m_j the bond count. This yields Euler's six-site formula immediately, whilst the increment recursion works also at nondyadic folds. The second product is the common parity constraint on all bonds, not a product of the original site marginals.

## Exact replay

The code uses integer bond weights and a uniform unnormalized start; it exhausts binary and ternary walks through length eight.
```js
function evalCode(W,D,p) {
 const P=W.length;if(D===0)return W.reduce((s,w)=>s*w[0],1n);
 if(D===P)return W.reduce((s,w)=>s*w.reduce((a,b)=>a+b,0n),1n);
 const H=P/p,q=Math.floor(D/H),r=D%H;
 const C=Array.from({length:p},()=>Array(p).fill(0));C[0][0]=1;
 for(let a=1;a<p;a++){C[a][0]=1;for(let b=1;b<=a;b++)C[a][b]=(C[a-1][b-1]+C[a-1][b])%p;}
 const V=Array.from({length:H},(_,i)=>Array.from({length:p},(_,c)=>{
 let Z=0n;
 for(let id=0;id<p**q;id++){
  let y=id,t=[];for(let j=0;j<q;j++){t.push(y%p);y=Math.floor(y/p);} t.push(c);
  let b=1n;for(let a=0;a<p;a++){let u=0;for(let j=0;j<=q;j++)u+=C[a][j]*t[j];b*=W[i+a*H][u%p];}
  Z+=b;
 }
 return Z;
 }));
 return evalCode(V,r,p);
}
function walk(L,D,p){
 const W=Array.from({length:L-1},(_,i)=>Array.from({length:p},(_,j)=>BigInt(1+(i+2*j)%5)));
 let P=1;while(P<D-1)P*=p;
 const A=Array.from({length:P},()=>Array(p).fill(1n));W.forEach((row,i)=>row.forEach((x,b)=>A[i%P][b]*=x));
 let Z=0n;
 for(let k=0;k<p**L;k++){
  let y=k,x=[];for(let i=0;i<L;i++){x.push(y%p);y=Math.floor(y/p);}
  const wt=W.reduce((v,w,i)=>v*w[(p+x[i+1]-x[i])%p],1n);
  let row=[...x];for(let i=0;i<D;i++)row=row.slice(1).map((b,j)=>(p+b-row[j])%p);
  if(!row.some(Boolean))Z+=wt;
 }
 if(Z!==BigInt(p)*evalCode(A,D-1,p))throw Error([L,D,p]);
}
for(const p of [2,3])for(let L=2;L<=8;L++)for(let D=1;D<L;D++)walk(L,D,p);
```
