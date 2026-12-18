# Weaving the Pascal period gives subexponential exact Markov cooling at every fold

[Euler's two-ended algorithm](https://github.com/eliottcassidy2000/math/blob/f3325d0e5c8190836a4d155a864cbf01a6731774/research/gilbreath-nonsymmetric-markov-two-ended-pascal.md) is fast near the endpoints of each dyadic interval. Splitting by **any dyadic stride** instead of just its endpoints gives a worst-case subexponential bound, with linear-time stripes around every fixed dyadic fraction. The step keeps arbitrary nonsymmetric nearest-neighbor weights, even zeros.

## Exact woven transfer at a grid point

Take 1≤D<L, period P the least power of two at least D, and any power-of-two divisor g of P. As before fold the physical bonds into K_i for i mod P, keeping the initial weight A at position zero. This folding is exact even if L<P because each admissible partial word has exactly one completion to an admissible period. Let q=P/g. For a grid depth E=tg, regard position ag+j as strand a and time j, with 0≤a<q and 0≤j<g.

In characteristic two Δ^g has exactly the two stride-g terms (S^g+1). Therefore a period belongs to C_E(P) iff **each** q-bit strand-register y_j=(x_j,x_(g+j),…,x_((q−1)g+j)) belongs to C_t(q), independently of other times. There are 2^t admissible register states. Between times j and j+1 the weight for vectors x,y is
```
  product over a of K_(ag+j)(x_a,y_a).
```
Only the last-to-first bond is twisted: use K_(ag+g−1)(x_a,y_(a+1 mod q)). It advances one strand because physical adjacency is still the original linear index. Absorb A into time zero at coordinate a=0. Thus a length-g transfer with a closing twist computes the full weight. Anchoring the first register and summing over it costs O(g q 2^(3t)) by direct matrix-vector multiplication. For fixed q, this is O(P) after folding, for every grid multiple E.

## Between grid points: two smaller repairs

* **Lower grid E≤D.** Fix the D−E high Pascal coefficients of degrees E,…,D−1; XOR their codeword into the local bits before building each bond. The remainder lies in C_E(P), so just run the woven transfer per displacement. This costs O(poly(P) · 2^(3E/g+D−E)) beyond folding.
* **Upper grid E≥D.** The woven transfer already guarantees the vanishing of coefficient indices ≥E. Retain a syndrome of only E−D bits for the missing coefficients D,…,E−1. Each register at time j contributes all of its q physical sites to that syndrome; XOR these contributions as the transfer runs, and keep only syndrome zero at closure. This costs O(poly(P) · 2^(3E/g+E−D)).

Choose the nearest grid multiple E (either when tied). The number of external coefficient bits is at most g/2 and t≤q. Taking g to be the least power of two at least sqrt(P) gives 3q+g/2≤4sqrt(P). Thus the exact worst-case arithmetic bound is
```
O(L + poly(P) · 2^(4 sqrt(P))).
```
More particularly for fixed q, depths within any fixed distance of any multiple of P/q take O(L+P) operations; no symmetry of the Markov matrices is required. One can choose the cheaper of this or Euler's original boundary bounds on a given instance. This proof does not assert a matching lower bound.

## Exact replay

Both repairs are independently checked for every dyadic stride, all folds D<L on all L=2,…,11, using nonnegative integer matrices with asymmetric and zero entries. The proof is arithmetic complexity for a synthetic weighted model, not a prime-gap law.
```js
function makecol(k,P){
 const a=new Uint8Array(P);for(let i=0;i<P;i++)a[i]=(i&k)===k?1:0;return a;
}
function codeword(num,t,q){
 let a=0;for(let i=0;i<q;i++){let v=0;
  for(let h=0;h<t;h++)if((i&h)===h)v^=(num>>h)&1;
  a|=v<<i;
 }return a;
}
function sumweight(K,A,D,g,E){
 const P=K.length,q=P/g,t=E/g,up=E>=D,
       b=Math.abs(E-D),W=Array.from({length:1<<t},(_,j)=>codeword(j,t,q));
 const checks=Array.from({length:g},(_,r)=>Array.from({length:1<<t},(_,j)=>{
  if(!up)return 0;let c=0;
  for(let h=0;h<b;h++)for(let a=0;a<q;a++){
   let s=a*g+r;if(((D+h)&s)===s&&(W[j]>>a&1))c^=1<<h;
  }return c;
 }));
 const shifts=up?[]:Array.from({length:b},(_,i)=>makecol(E+i,P));
 let total=0n;
 for(let mask=0;mask<(up?1:1<<b);mask++){
  const Q=Array.from({length:g},(_,r)=>{
   let shift=0;for(let a=0;a<q;a++)for(let j=0;j<b&&!up;j++)
    if(mask>>j&1)shift^=shifts[j][a*g+r]<<a;
   return W.map(v=>v^shift);
  });
  const bond=(i,x,y,end)=>{
   let G=1n;for(let a=0;a<q;a++)G*=K[a*g+i][x>>a&1][y>>((a+(end?1:0))%q)&1];
   return G;
  };
  const m=up?(1<<b):1;
  for(let first=0;first<W.length;first++){
   let H=Array.from({length:W.length},()=>Array(m).fill(0n));
   H[first][checks[0][first]]=A[Q[0][first]&1];
   for(let i=1;i<g;i++){
    const U=Array.from({length:W.length},()=>Array(m).fill(0n));
    for(let f=0;f<W.length;f++)for(let h=0;h<W.length;h++){
     let a=bond(i-1,Q[i-1][f],Q[i][h],false);
     for(let c=0;c<m;c++)U[h][c^checks[i][h]]+=H[f][c]*a;
    }H=U;
   }
   for(let j=0;j<W.length;j++)total+=H[j][0]*bond(g-1,Q[g-1][j],Q[0][first],true);
  }
 }return total;
}
for(let L=2;L<=11;L++)for(let D=1;D<L;D++){
 let P=1;while(P<D)P*=2;
 const A=[2n,3n],K=Array.from({length:P},()=>[[1n,1n],[1n,1n]]),
 B=Array.from({length:L-1},(_,i)=>[[BigInt((3*i+1)%7),2n],[3n,BigInt(i%4)]]);
 for(let j=0;j<L-1;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)K[j%P][a][b]*=B[j][a][b];
 let ref=0n;for(let v=0;v<(1<<L);v++){
  const a=Array.from({length:L},(_,i)=>v>>i&1);let Q=a;
  for(let k=0;k<D;k++)Q=Q.slice(1).map((x,i)=>x^Q[i]);
  if(Q.some(Boolean))continue;
  ref+=B.reduce((s,b,i)=>s*b[a[i]][a[i+1]],A[a[0]]);
 }
 for(let g=1;g<=P;g*=2)for(const E of new Set([Math.floor(D/g)*g,Math.ceil(D/g)*g]))
  if(sumweight(K,A,D,g,E)!==ref)throw Error([L,D,g,E]);
}
```
