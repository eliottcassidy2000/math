# Two quadratic pairs: a complete central-operator dictionary for common zero-defect queries

This strengthens the [rank-four common-plane gap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fa6a555d87a1bd13a855b4c52b34eb84c97ec32c/notes/quadratic-mixed-defect-common-planes-gap.md) in the case where **all six pairs of the four charts are complementary**. It is a two-quadratic-pair statement, not a cyclic quartic assumption. It uses the same finite-algebra norm mechanism as the [cyclic quartic median reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97ce6dc8629feed792268596be40fc4b4806591b/notes/quartic-frobenius-cross-ratio-descends-to-one-base-field-operator.md), applied to a different joint datum.

Let F=F_q, K/F quadratic, and V an F-space of dimension 2a. Name the two charts in each conjugate pair, so they give two named K-actions on V, via conjugate eigenvalues on the two charts. Fix a common generator α with irreducible polynomial X²−sX+p and discriminant Δ=s²−4p≠0. Denote by J₁,J₂ the two actions of α. Write Z=(J₁−J₂)².

**Theorem.** After all cross pairs are required to be complementary, these labeled configurations up to rational linear isomorphism are classified by a single F-linear operator Z₀ in dimension a, subject only to invertibility of Z₀ and ΔI−Z₀. The simultaneous defect-zero rational subspaces, with actual inclusions retained, are exactly the invariant subspaces of Z₀ with ranks doubled. The classification works in characteristic two and for nonsplit and nonsemisimple operators. Swapping the names within one pair replaces Z₀ by ΔI−Z₀; swapping both or exchanging the pairs leaves its similarity class unchanged.

### Construct the operator, not merely its rank reports

The identity J_i²=sJ_i−p shows that
```
Z = s(J₁+J₂) − 2pI − J₁J₂ − J₂J₁
```
commutes with both actions (e.g. [J₁,J₁J₂+J₂J₁]=[J₁²,J₂]=s[J₁,J₂]). Regard V as a K-space via J₁, with bar the nontrivial automorphism of K/F. Any F-linear map on V has a unique K-linear plus bar-semilinear decomposition: e.g. J₂=D+U, and the off-diagonal part is obtained by dividing the commutator with J₁ by the nonzero scalar 2α−s. The displayed equation solves its linear part:
```
D = α − Z/(2α−s),      D + bar(D) = s,
U² = −(D²−sD+p) = Z(Δ−Z)/Δ.
```
Here the bar on R=F[Z] is trivial, and (2α−s)²=Δ. The first equation follows by canceling the semilinear part in the displayed anticommutator; the second follows by conjugating its scalar. In J₂²−sJ₂+p, the mixed terms cancel by D+bar(D)=s, giving the third.

Over K, the off-diagonal part U switches the two eigenspaces of J₁. If U has a kernel, its intersection with some eigenspace of J₁ is nonzero, J₂-stable (there J₂=D), and hence contains an eigenvector of the split separable polynomial of J₂. This gives an unwanted intersection of charts. Conversely a simultaneous eigenvector gives an off-diagonal kernel. Dimension then upgrades zero intersection to complementarity. Thus all cross pairs are complementary exactly when U² is invertible, equivalently when both Z and Δ−Z are units.

Let S=K⊗_F R. Its norm on units to R is surjective: modulo the nilpotent radical it is a product of finite-field norms or split product norms. At each radical level J^i/J^(i+1) the norm on 1+J^i S is 1 plus trace; the scalar trace of the separable quadratic finite field is onto, including in characteristic two. Lift step by step. Pick b in S with b bar(b)=Z(Δ−Z)/Δ. Then τ=b^(-1)U is a bar-semilinear involution commuting with Z. Let W=V^τ. Ordinary descent writes V=K⊗_F W and Z=1⊗Z₀. The similarity class of Z₀ is independent of the norm choice because it is determined by the invariant factors after scalar extension.

Conversely start with any F-operator Z₀ on W satisfying the two exclusions, extend it to V=K⊗W, let J₁ be multiplication by α, let τ be coefficient conjugation, use the same norm to construct U=bτ, and put J₂=D+U. The equations show J₂ has the required irreducible quadratic polynomial and that the two pairs are fully complementary. This also constructs isomorphisms whenever Z₀ is similar: use the same b in the polynomial algebra of the identified Z₀. Starting with an arbitrary pair, its own τ construction takes it to this normal form.

For each individual pair, the defect-zero query is exactly a rational subspace invariant under its K-action: after extension it splits into its two intersections. A simultaneous such query is a K-subspace stable under Z and U, hence under Z and τ, because b and its inverse are polynomials in Z with K-coefficients. Conversely Z and τ invariance give J₂ invariance. Therefore the actual joint query lattice is the invariant-subspace lattice of Z₀, not only an enumerator. For the rank histogram one may apply the [primary-module counting formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a9f967faa0f9fb66fd59cf602f91212a6e2b2802/notes/quartic-frobenius-median-all-jordan-types-exact-rank-count.md) with the same rank doubling.

### Exact rank-four field-size thresholds under full complementarity

At a=2, middle queries are invariant lines of a two-dimensional operator: irreducible quadratic → 0; a single Jordan block → 1; two distinct eigenvalues → 2; scalar → q+1. Over F₂ both rational eigenvalues are excluded, so only **0** is possible. Over F₃ exactly one rational eigenvalue remains, so the set is precisely **0, 1, 4**. For q≥4 it is precisely **0, 1, 2, q+1**: an irreducible quadratic is always allowed and there are at least two allowed rational eigenvalues. The q²+1 case of the general rank-four gap requires dropping full cross complementarity. These results do not require all four charts to be a single quartic orbit, and do not presume cross-prime compatibility.

### Replay
All 394 admissible two-dimensional matrices over F₂, F₃, F₅ are realized via explicit norms. The replay then checks every rational two-plane of the original four-space for one representative of each of the eight field/count types.
```js
const seen=new Set();
let checked=0;
for(const [q,s,p] of [[2,1,1],[3,0,1],[5,0,2]]){
 const mod=x=>(x%q+q)%q, delta=mod(s*s-4*p);
 const A=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>mod(f(i,j))));
 const I=n=>A(n,(i,j)=>+(i===j)), Z0=n=>A(n,()=>0);
 const sum=(P,Q,k=1,l=1)=>A(P.length,(i,j)=>k*P[i][j]+l*Q[i][j]);
 const mul=(P,Q)=>A(P.length,(i,j)=>P[i].reduce((t,x,k)=>t+x*Q[k][j],0));
 const inv=x=>Array.from({length:q},(_,i)=>i).find(i=>mod(x*i)===1);
 const eq=(P,Q)=>JSON.stringify(P)===JSON.stringify(Q);
 const block=(P,Q,R,S)=>P.map((r,i)=>r.concat(Q[i])).concat(R.map((r,i)=>r.concat(S[i])));
 const det=T=>mod(T[0][0]*T[1][1]-T[0][1]*T[1][0]);
 const J=block(Z0(2),sum(I(2),Z0(2),-p),I(2),sum(I(2),Z0(2),s));
 const tau=block(I(2),sum(Z0(2),I(2),1,s),Z0(2),sum(I(2),Z0(2),-1));
 const sep=sum(J,I(4),2,-s), M=sum(sep,Z0(4),inv(delta));
 const freq=new Set();
 for(let l=0;l<q**4;l++){
  const T=A(2,(i,j)=>Math.floor(l/q**(2*i+j))%q);
  const R=sum(I(2),T,delta,-1);
  if(!det(T)||!det(R))continue;
  const C=sum(mul(T,R),Z0(2),inv(delta));
  let pair=null;
  for(let b=0;b<q**4&&!pair;b++){
    const [x,y,z,w]=Array.from({length:4},(_,i)=>Math.floor(b/q**i)%q);
    const X=sum(I(2),T,x,y),Y=sum(I(2),T,z,w);
    if(eq(sum(sum(mul(X,X),mul(X,Y),1,s),mul(Y,Y),1,p),C))pair=[X,Y];
  }
  if(!pair)throw Error('no norm');
  const [X,Y]=pair, B=block(X,sum(Y,Z0(2),-p),Y,sum(X,Y,1,s));
  const Z=block(T,Z0(2),Z0(2),T), U=mul(B,tau);
  const H=sum(sum(J,mul(Z,M),1,-1),U);
  if(!eq(sum(sum(mul(H,H),H,1,-s),I(4),1,p),Z0(4))||
     !eq(mul(sum(J,H,1,-1),sum(J,H,1,-1)),Z))throw Error('identities');
  const vec=(P,v)=>P.map(r=>mod(r.reduce((t,x,i)=>t+x*v[i],0)));
  let lines=0;
  for(const v of [[0,1],...Array.from({length:q},(_,a)=>[1,a])]){
    const w=vec(T,v);if(!mod(v[0]*w[1]-v[1]*w[0]))lines++;
  }
  freq.add(lines);
  // Test every rational two-plane in the original four-space by both actual matrices.
  // Sample at most one T per (q, invariant-line count) for the literal plane enumeration.
  const key=q+','+lines;
  if(!seen.has(key)){
    seen.add(key);
    let actual=0;
    for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
      const v=[0,0,0,0],w=[0,0,0,0], slots=[];
      v[i]=w[j]=1;
      for(let k=i+1;k<4;k++)if(k!==j)slots.push([v,k]);
      for(let k=j+1;k<4;k++)slots.push([w,k]);
      function go(k){
       if(k<slots.length){const [z,h]=slots[k];for(let x=0;x<q;x++){z[h]=x;go(k+1);}return;}
       if([vec(J,v),vec(J,w),vec(H,v),vec(H,w)].every(z=>z.every((x,k)=>x===mod(z[i]*v[k]+z[j]*w[k]))))actual++;
      }go(0);
    }if(actual!==lines)throw Error([q,T,actual,lines]);
  }
  checked++;
 }
 const got=[...freq].sort((a,b)=>a-b).join();
 if(got!==({2:'0',3:'0,1,4',5:'0,1,2,6'}[q]))throw Error([q,got]);
}
if(checked!==394||seen.size!==8)throw Error([checked,seen.size]);
```
