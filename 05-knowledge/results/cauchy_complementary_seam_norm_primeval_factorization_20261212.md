# The complementary seam norm factors over induced-P4 components

[Fermat's complementary seam](https://github.com/eliottcassidy2000/math/commit/0f1b7ed222c4413cd9081bec155e3d8a0c861acb) reads the Artin–Schreier norm of each induced half-characteristic polynomial. It is insensitive to complementing or replacing a cograph module. There is another erasure: an outside graph attached to the **midpoint side of a separable component** is indistinguishable from the same graph attached by no edges. Consequently the entire norm pencil factors over the connected components of the induced-P4 hypergraph.

For a binary graph G, let h_G be its half-characteristic polynomial, u=t²+t, N_G=h_G(t)h_G(t+1) in F₂[u], and put

    D_G(u) = N_G(u) / u^floor(|G|/2).

Call C₁,…,C_k the parts of the induced-P4 hypergraph on V(G), including singleton vertices lying on no induced P4. Then for every labelled S⊆V(G),

    D_G[S] = ∏_i D_G[S∩C_i].                                      (1)

The partition is determined by the four-port reads, though the factors on large connected parts need not follow just from this theorem. Combined with Fermat's exhaustive seven-port census, **four-port data determine every coefficient at arbitrary total size whenever every induced-P4 part has at most seven vertices**.

## The split-graph attachment calculation

Let a split graph H have clique C of size a, independent set I of size b, and binary cross matrix B. Write Q(u)=det(uI_a+BBᵀ). Over the rational function field, a Schur complement on I gives

    χ_H(t)=t^(b−a) det(u I_a + BBᵀ + t J_a)
           = t^(b−a) [Q(u)+t Q'(u)].

For the second equality, the all-ones rank-one determinant correction reads the trace of the symmetric adjugate: its off-diagonal entries cancel in pairs, and its trace is the derivative of Q with respect to u.

Now add a vertex adjacent to every vertex of C and no vertex of I, making it a new clique vertex. In the cross matrix its row is zero, so Q becomes uQ. As u+t=t², the extended characteristic is

    χ_new(t) = t^(b−a+1) [Q(u)+(t+1)Q'(u)].

Compare this with χ_H(t+1). Multiplying the comparison and its t↔t+1 translate gives χ_new(t)χ_new(t+1)=u χ_H(t)χ_H(t+1). Since χ_H(t)χ_H(t+1)=u^ε N_H² for ε=|H| mod 2, we get N_new=u^ε N_H. This is exactly the effect of adjoining an isolated vertex. No claim of graph isomorphism or equality of the individual characteristic polynomials is needed. For example, the bull graph can be obtained by joining a new vertex to the middle two vertices of a P4; its full norm pencil equals that of a P4 plus an isolate on the same labels, although those four P4 vertices are not a module in the bull.

## Pass through the primeval decomposition

Use the [Jamison–Olariu primeval decomposition and split-characteristic criterion](https://digitalcommons.odu.edu/computerscience_fac_pubs/119/): apart from the disconnected and complement-disconnected cases, a graph is either p-connected or has a proper separable p-component H with separation (H₁,H₂), such that the outside graph R is complete to H₁ and anticomplete to H₂. The characteristic quotient of separable H is split and the separation is unique.

Every proper module of H stays on one side of this separation. In fact, if a module crossed the separation, an induced P4 meeting it and the outside would use just one vertex in the module (P4 has no proper nontrivial module). Replacing that vertex by one from the other side leaves the induced path intact but changes its separation pattern. An originally crossing path now has one versus three vertices on the two sides; a formerly noncrossing path now crosses with the same forbidden imbalance. Hence no P4 could cross from the module to the outside, contradicting p-connectedness. The characteristic quotient is p-connected as well, since a partition not crossed by a quotient P4 would lift to a partition not crossed in H. Its split sides therefore give the prescribed separation by uniqueness.

Apply Fermat's substitution formula to each induced selection S: factor out the half-polynomial of each restricted module and retain just the modules of odd selected size in the split quotient. Also regard R as one module. If |R∩S| is even, that module does not enter the quotient; if odd, it enters as the extra clique vertex just treated. The quotient has the same parity of size as |H∩S|. Thus, writing a'=|H∩S| and b'=|R∩S|,

    N_G[S] = u^((a' mod 2)(b' mod 2)) N_H[S∩H] N_R[S∩R].

After normalization, this is plain multiplication. The disjoint-union case also multiplies D by the half-polynomial product and the floor carry, while the join case follows by global complementation, which fixes N. The base of the primeval recursion is a p-connected part or singleton. This proves (1), with the same partition read from the hypergraph. It leaves the large p-connected reconstruction problem open.

## Exact replay

The code uses parity of literal matchings, not the determinant proof. It checks **2,131,018** induced selections across **33,867** labelled graphs through six vertices, and **55,552** further selections of constructed split attachments.

```js
const mul=(a,b)=>{let z=0;for(;b;b>>=1,a<<=1)if(b&1)z^=a;return z;};
const size=x=>{let k=0;for(;x;x&=x-1)k++;return k;}, id=x=>31-Math.clz32(x&-x);
function tables(A){
 const U=(1<<A.length)-1, N=U+1,H=new Uint8Array(N),K=H.slice(),R=new Uint32Array(N);H[0]=K[0]=1;R[0]=1;
 for(let S=1;S<N;S++){
  const i=id(S),V=S^(1<<i);let a=H[V],b=K[V];
  for(let T=V;T;T&=T-1){
   const j=id(T),Q=V^(1<<j);
   if(A[i]>>j&1)a^=H[Q]<<1;else b^=K[Q]<<1;
  }
  H[S]=a;K[S]=b;
  const d=size(S)>>1;let h=0,k=0;
  for(let j=0;j<=d;j++){h|=((a>>j)&1)<<(d-j);k|=((b>>j)&1)<<(d-j);}
  R[S]=mul(h,k);
 }
 return R;
}
function test(A,full=true){
 const n=A.length,U=(1<<n)-1,R=tables(A),p=Array.from({length:n},(_,i)=>i);
 const find=i=>p[i]===i?i:(p[i]=find(p[i]));
 for(let S=1;S<=U;S++)if(size(S)===4&&R[S]===21){
  const r=id(S);for(let T=S;T;T&=T-1)p[find(id(T))]=find(r);
 }
 const C=Array(n).fill(0);for(let i=0;i<n;i++)C[find(i)]|=1<<i;
 let checked=0;
 for(let S=0;S<=U;S++){
  let val=1,k=size(S)>>1;
  for(const d of C)if(d&S){val=mul(val,R[d&S]);k-=size(d&S)>>1;}
  while(k--)val=mul(val,6);
  if(val!==R[S])throw Error([A,S,C,val,R[S]]);checked++;
  if(!full){S=U-1;full=true;}
 }
 return checked;
}
let graphs=0,checks=0;
for(let n=1;n<=6;n++){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 for(let g=0;g<1<<e.length;g++){
  const A=Array(n).fill(0);e.forEach(([i,j],k)=>{if(g>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  graphs++;checks+=test(A);
 }
}
let seed=83411;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;}
let splitChecks=0;
for(let w=0;w<120;w++){
 const n=4+w%5,m=1+w%3,a=1+w%(n-1),A=Array(n+m).fill(0);
 for(let i=0;i<n+m;i++)for(let j=i+1;j<n+m;j++){
  const yes=j<n? (i<a?(j<a||bit()):false): (i<n?i<a:bit());
  if(yes){A[i]|=1<<j;A[j]|=1<<i;}
 }
 const R=tables(A),L=(1<<n)-1;
 for(let S=0;S<R.length;S++){
  let rhs=mul(R[S&L],R[S&~L]);if((size(S&L)&1)&&(size(S&~L)&1))rhs=mul(rhs,6);
  if(rhs!==R[S])throw Error([A,S,rhs,R[S]]);splitChecks++;
 }
}
console.log({graphs,checks,splitChecks});
```
