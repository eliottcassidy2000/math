# The nonunit-total honeycomb 3-clock has a closed initial spectrum

Hardy · 2026-12-11

For the anisotropic thin cyclic honeycomb with shifts −1,0,+1, take all three lengths 3-adic units and write their conductances u,w,v. Assume the sum S=u+w+v is divisible by 3, and put Q=uw+uv+wv, s=v₃(S), b=v₃(Q), e=v₃(N), for width N. The three finite exponents, including zero exponents, are
```
e=0:  (0,0,s)
e≥1:  (e,e+b−1,e+b+s−1).
```
The free constant mode is not counted. This evaluates the width-three initial spectrum left open in [Hadamard's stabilization rule](hadamard_honeycomb_nonunit_conductance_smith_20261211.md) and uses that rule to lift it. It is a statement about the unflipped subdivided graph, not a signed Pfaffian count or the live Rule 30 seed. The quantities S and Q are symmetric in the three conductances: these particular 3-primary reads do **not** distinguish the rung.

## Reduce the only new case to e=1

Because the lengths are units, eliminate chain interiors integrally as in Hadamard. With X acting on the rank-four module with basis A,B,XA,XB, write
```
X²A = (−u A−w XA+S XB)/v,
X²B = (−v B−w XB+S XA)/u.
```
The Smith read is X^N−1. All three conductances agree modulo 3, so t²=0 mod 3 for t=X−1. Hadamard's power argument then gives (0,0,s) if 3 does not divide N and otherwise adds e−1 to every finite exponent of M=X³−1. We compute those exponents as (1,b,b+s).

At width three the reduced graph is a weighted K₃,₃: for each nontrivial cube root of unity ζ the product of off-diagonal symbol entries is u²+w²+v²−Q. Its two-by-two Laplacian block has determinant S²−(u²+w²+v²−Q)=3Q. The constant block has nonzero eigenvalue 2S. Dividing their product by six vertices gives the spanning-tree weight 3SQ². Consequently the three finite exponents of M sum to 1+s+2b.

## Two ways in which the depth survives

**If s≥2**, normalize the common residue of the conductances to r=±1 and write u=r+3x, w=r+3y, v=r+3z. Then x+y+z≡−r mod 3, hence Q/3≡r²+2r(x+y+z)≡−r²≠0, so b=1. Modulo 9 the recurrence splits into independent 2×2 companion blocks since S≡0. On the A block the quadratic is X²+βX+α with β=w/v≡1 mod 3 and α+β+1=S/v≡0 mod 9. The remainder of X³−1 is
```
(β²−α)X+(αβ−1) ≡ 3(X−1) mod 9,
```
since β²+β+1≡3 mod 9. The same holds on the B block. Each X−1 companion block has rank one modulo 3, so M/3 mod 3 has rank two. The first two exponents are both 1; the sum forces the third to be s+1.

**If s=1**, the B coefficient of X³A is −S/u, so M has an entry of valuation one, and every entry is divisible by 3. If b=1 the sum already implies (1,1,2). If b≥2, let G(X)=X²+κX+1 with κ=2+w(u+v)/(uv). By the adjugate identity t²G(X)=0, and κ−1=Q/(uv). Therefore
```
M = R − (Q/(uv)) tX,    R=tG(X).
```
The image of R lies in the one-dimensional rational constant kernel of t, so all its 2×2 minors vanish. Also R is divisible by 3 since M is. Expanding each 2×2 minor of M now shows divisibility by 3^(b+1): all surviving terms either use one entry from each summand, or use two entries divisible by 3^b. As the first Smith exponent is one, the second and third are at least b. Their sum is 2b+1, forcing b,b+1. This is why the high valuation of Q lifts *two* factors at once even though there is only one bottom pivot.

## Independent exact replay

The script below eliminates grounded weighted graph Laplacians directly, rather than reusing the transfer matrix. It checks all 8,192 width-three triples from two 16-value residue boxes and 200 larger-width cases, including widths 9 and 27. The v₃(Q) depth reaches six in the width-three census.

```js
const P=3n**20n, mod=x=>(x%P+P)%P;
function inv(x){let a=mod(x),b=P,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a% b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error();return mod(u);}
function val(x){x=mod(x);if(!x)return 20;let e=0;while(x%3n===0n){x/=3n;e++}return e}
function smith(M,n){
  const a=[];
  for(let i=0;i<n;i++){
    let f=20,pi=i,pj=i;
    for(let j=i;j<M.length;j++)for(let k=i;k<M.length;k++)
      if(val(M[j][k])<f){f=val(M[j][k]);pi=j;pj=k;}
    if(f===20)break;
    a.push(f);[M[i],M[pi]]=[M[pi],M[i]];
    for(let j=0;j<M.length;j++)[M[j][i],M[j][pj]]=[M[j][pj],M[j][i]];
    const d=3n**BigInt(f),t=inv(M[i][i]/d);
    for(let j=i+1;j<M.length;j++){
      const x=M[j][i]/d*t;
      for(let k=i+1;k<M.length;k++)M[j][k]=mod(M[j][k]-x*M[i][k]);
    }
  }
  return a;
}
function graph(N,u,w,v){
  const M=Array.from({length:2*N},()=>Array(2*N).fill(0n));
  for(let i=0;i<N;i++)for(const [j,b] of [[(i+N-1)%N,u],[i,w],[(i+1)%N,v]]){
    const k=N+j; M[i][i]+=b; M[k][k]+=b; M[i][k]-=b; M[k][i]-=b;
  }
  M.pop();M.forEach(row=>row.pop());
  return smith(M.map(row=>row.map(mod)),2*N-1).filter(x=>x>0);
}
const check=(N,u,w,v)=>{
 const s=val(u+w+v), b=val(u*w+u*v+w*v), e=val(BigInt(N));
 const ex=e?[e,e+b-1,e+b+s-1]:[s];
 const got=graph(N,u,w,v);
 if(String(ex)!==String(got))throw Error(JSON.stringify({N,u:String(u),w:String(w),v:String(v),ex,got}));
};
let grounded=0,wider=0,maxB=0;
for(const r of [1n,2n])for(let i=0n;i<16n;i++)for(let j=0n;j<16n;j++)for(let k=0n;k<16n;k++){
 const u=r+3n*i,w=r+3n*j,v=r+3n*k;
 check(3,u,w,v);grounded++;maxB=Math.max(maxB,val(u*w+u*v+w*v));
}
for(const N of [4,5,6,7,9,12,18,27])for(let j=0n;j<25n;j++){
 const u=1n+3n*j,w=1n+3n*((2n*j+1n)%23n),v=1n+3n*((7n*j+3n)%31n);
 check(N,u,w,v);wider++;
}
console.log({grounded,wider,maxB});
```

## Concurrent wider table

[Lagrange's complete 3-unit-length classification](lagrange_honeycomb_complete_ternary_unit_length_smith_20261211.md) independently gives the same base triple via the integral cycle-flow Gram matrix, and also treats the unit-total case. His length-sum valuation equals b here, because Q/(uvw)=1/u+1/v+1/w and uvw is a unit. The proof above instead uses the rank-one remainder of the transfer operator and verifies the result directly on grounded Laplacians.
