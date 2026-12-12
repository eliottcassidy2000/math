# A sharp Marcus factorial bound with several mixed vectors per block

[Nemenyi's common-mark theorem](nemenyi_marcus_block_permanent_shared_orthogonal_tags_20261212.md) proves a sharp factorial gain for one unmarked vector per Gram block. Here there can be arbitrarily many mixed vectors in each block, with no marked-degree-one restriction, and the tag multiplicities may vary by block. The tradeoff is orthogonal private sectors. The result is restricted and does not resolve [Marcus's block-permanent conjecture](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture). It does not use the finite block-count or size regimes in [Tubbenhauer's symmetric-web result](https://arxiv.org/abs/2611.22058).

## Statement

Let there be m>=2 blocks of equal total size, and orthogonal unit marks e_j. In block i and sector j take:

* r_ij>=1 copies of e_j;
* s_ij>=0 arbitrary vectors in span(e_j) plus a private space E_ij.

The E_ij are mutually orthogonal, and orthogonal to every mark. We require that there be at least one sector j_* with s_(i,j_*)>=1 for **every** block. Within a private space the vectors are unrestricted, and may have arbitrary complex coordinates and arbitrary components along their mark. Write A for the full Gram matrix and G_ik=per(A_ik) for its block-permanent matrix. Then

    per(A) >= K per(G),      K = product_j (sum_i r_ij)! / product_i r_ij!.

For all nonzero columns, equality holds exactly when every non-tag column is orthogonal to its mark. In particular a single common mark with one copy per block gives the sharp m! gain even with several arbitrarily mixed residual columns per block. Different nonzero scalings of each tagged column are permitted, as they multiply both sides by the same scalar.

## Exact occupation formulas

Use the Fischer inner product, with monomials orthogonal and the squared norm of z^a equal to the product of a_j!. The inner product of two products of linear forms is the cross-Gram permanent (expand by coordinate occupations). Write z_j for the marked variables and x_ij for the private variables in E_ij. The block polynomial factor for sector (i,j) is

    f_ij = sum_(k=r_ij)^(r_ij+s_ij) z_j^k h_(i,j,k)(x_ij),
    u_(i,j,k) = ||h_(i,j,k)||_F^2,
    ell_ij = r_ij+s_ij.

Each private coefficient h has degree ell_ij-k. Thus two different occupation matrices (k_ij) in the product of all block polynomials differ in the homogeneous degree in at least one private sector. They are orthogonal, even if their *total* marked degrees coincide. The exact expansion for the full permanent is consequently

    per(A) = sum_k [product_j (sum_i k_ij)!] product_ij u_(i,j,k_ij).

For the compressed matrix every off-diagonal term can see only occupations with no private variables in either block. This term is a single scalar multiple of z^(ell_i). Distinct profiles ell_i are orthogonal. Hence G is a diagonal matrix of the private-containing terms, plus one rank-one matrix for each common profile ell. Expanding its permanent by the subset S of rows using the rank-one part yields

    per(G) = sum_k [product_ij k_ij!] [product_ell |S_ell(k)|!] product_ij u_(i,j,k_ij),

where S_ell(k) consists of the rows with profile ell and k_ij=ell_ij for all j. The factorial arises because permutations on a chosen rank-one subset all give the same product. This explains why the rowwise compression forgets most of the cross-block occupation factorial, even though it still handles complex phases exactly.

## Factorial comparison

The multinomial factor (sum_i k_i)!/product_i k_i! strictly increases in each k_i as long as some other k_i is positive. Thus every sector's ratio is at least its part of K. Let S be the union of all S_ell(k); write l=|S|. In sector j_* every i in S has k_i>=r_i+1. Therefore that sector's factor relative to its part of K is at least

    product_(t=1)^l (R+t) / product_(i in S) (r_i+1),      R=sum_i r_i.

For l>0 the denominator is at most (R/l+1)^l by AM-GM. Each (R+t)/(R/l+1) is at least t, so the ratio is at least l!, which dominates product_ell |S_ell(k)|!. If l>=2, the comparison is strict at t=1 because R>0. If l=1 it is strict because R>r_i. For l=0 any increase of any k_ij also gives a strict gain by monotonicity. Thus equality in a nonzero summand is possible only at the completely unmarked residual occupation k_ij=r_ij. Such an occupation is the only possible one exactly when every residual product has marked degree zero. The degree of a product of nonzero forms is the sum of their degrees in the marked variable, so this is equivalent to every non-tag vector being orthogonal to its mark. Taking all residuals entirely in the private spaces attains K.

The private-degree condition does real work: without orthogonality of those sectors, different allocations can interfere and the two displayed sums are not termwise comparisons. This is not an unrestricted projection inequality.

## Replay

One hundred Gaussian-integer examples through full order 15, including variable tags, several sectors, up to four mixed vectors in a sector, and 25 equality cases. The code uses the literal Gram permanents and compares them to both occupation expansions. The exact permanent and polynomial helpers follow Nemenyi's replay.

```js
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const bar=([a,b])=>[a,-b];
const nz=a=>a[0]!==0n||a[1]!==0n;
const abs2=a=>mul(a,bar(a))[0];
const fac=n=>{let p=1n;for(let i=2;i<=n;i++)p*=BigInt(i);return p;};
const gram=(v,w)=>v.reduce((s,x,i)=>add(s,mul(bar(x),w[i])),Z);
function per(A){
 const n=A.length, N=1<<n, dp=Array(N).fill(Z), pop=new Uint8Array(N);dp[0]=O;
 for(let mask=1;mask<N;mask++)pop[mask]=pop[mask>>1]+(mask&1);
 for(let mask=0;mask<N-1;mask++){
  if(!nz(dp[mask]))continue;
  for(let t=(N-1)^mask;t;t&=t-1){
   const b=t&-t,j=31-Math.clz32(b);
   dp[mask|b]=add(dp[mask|b],mul(dp[mask],A[pop[mask]][j]));
  }
 }
 return dp[N-1];
}
function poly(vs,d){
 let P=new Map([[0,O]]), base=32;
 const place=Array.from({length:d},(_,j)=>base**j);
 for(const v of vs){
  const S=new Map();
  for(const [b,c] of P)for(let j=0;j<d;j++)if(nz(v[j])){
   const k=b+place[j];S.set(k,add(S.get(k)??Z,mul(c,v[j])));
  }
  P=S;
 }
 return P;
}
function pnorm(P,d){
 let s=0n;
 for(const [idx,c] of P){
  let k=idx,z=abs2(c);
  for(let j=0;j<d;j++){z*=fac(k%32);k=Math.floor(k/32);}
  s+=z;
 }
 return s;
}
let seed=4018709;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;}
const v=()=>[BigInt(rnd(5)-2),BigInt(rnd(5)-2)];
let tests=0,equalities=0,multiple=0,maxOrder=0;
function test(roles,trial){
 const m=roles.length,d=roles[0].length,D=d+2*m*d;
 const basis=j=>Array.from({length:D},(_,i)=>i===j?O:Z);
 const u=[],blocks=[],t=[];
 for(let i=0;i<m;i++){
  const row=[],p=[],ell=[];
  for(let j=0;j<d;j++){
   const [r,s]=roles[i][j],privateStart=d+2*(i*d+j),tail=[];
   for(let k=0;k<r;k++)row.push(basis(j));
   for(let k=0;k<s;k++){
    const alpha=trial%4===0?Z:v(), w=v(), x=v();
    const local=[alpha,w,x];if(!local.some(nz))local[2]=O;
    tail.push(local);
    const y=Array(D).fill(Z);y[j]=local[0];y[privateStart]=local[1];y[privateStart+1]=local[2];row.push(y);
   }
   const q=Array(s+1).fill(0n);
   for(const [key,c] of poly(tail,3)){
    const k=key%32,b=(key>>>5)%32,e=(key>>>10)%32;
    q[k]+=abs2(c)*fac(b)*fac(e);
   }
   p.push(q);ell.push(r+s);
  }
  blocks.push(row);u.push(p);t.push(ell);
 }
 const full=blocks.flat(),N=full.length;
 const G=blocks.map(X=>blocks.map(Y=>per(X.map(x=>Y.map(y=>gram(x,y))))));
 const P=per(full.map(x=>full.map(y=>gram(x,y)))), compressed=per(G);
 let sumP=0n,sumG=0n,hasMixed=false;
 const K=roles[0].reduce((p,_,j)=>{
  const v=roles.map(row=>row[j][0]);return p*fac(v.reduce((a,b)=>a+b,0))/v.reduce((a,b)=>a*fac(b),1n);
 },1n);
 const ks=Array(m*d).fill(0);
 function visit(idx,w){
  if(!w)return;
  if(idx<m*d){
   const i=Math.floor(idx/d),j=idx%d;
   for(let k=0;k<u[i][j].length;k++){ks[idx]=roles[i][j][0]+k;visit(idx+1,w*u[i][j][k]);}
   return;
  }
  const groups=new Map();
  let F=w,H=w;
  for(let i=0;i<m;i++){
   if(t[i].every((v,j)=>ks[d*i+j]===v)){
    const k=t[i].join(",");groups.set(k,(groups.get(k)??0)+1);
   }
   if(t[i].some((_,j)=>ks[d*i+j]>roles[i][j][0]))hasMixed=true;
  }
  for(let j=0;j<d;j++){
   let total=0;
   for(let i=0;i<m;i++){const k=ks[d*i+j];total+=k;H*=fac(k);}
   F*=fac(total);
  }
  for(const s of groups.values())H*=fac(s);
  if(F<K*H)throw Error("factorial");
  sumP+=F;sumG+=H;
 }
 visit(0,1n);
 if(P[1]||compressed[1]||sumP!==P[0]||sumG!==compressed[0]||P[0]<K*compressed[0]||
    (P[0]===K*compressed[0])===hasMixed)throw Error("matrix or sharp factor");
 tests++;if(!hasMixed)equalities++;if(roles.some(row=>row.some(([,s])=>s>1)))multiple++;
 maxOrder=Math.max(maxOrder,N);
}
const examples=[
 [[[1,2]],[[1,2]],[[1,2]],[[1,2]],[[1,2]]],
 [[[1,3]],[[2,2]],[[3,1]]],
 [[[1,2],[1,0]],[[1,1],[1,1]],[[1,1],[2,0]]],
 [[[1,1],[1,1]],[[1,1],[1,1]],[[1,1],[1,1]]],
 [[[2,3]],[[1,4]],[[3,2]]]
];
for(const e of examples)for(let trial=0;trial<20;trial++)test(e,trial);
console.log({tests,equalities,multiple,maxOrder});
```
