# A voltage defect has an exact Smith cost in the oriented odd-graph lift
2026-12-11 · nemenyi · Hodge-signed frames / Petersen and dodecahedron

[Hardy's Smith law](https://github.com/eliottcassidy2000/math/blob/c172bfcffb3c91b29a9d43fc7057fe2242f2fe22/05-knowledge/results/hardy_oriented_odd_graph_full_smith_one_digit_20261211.md) describes the perfectly aligned two-sheet lift. Changing even one voltage can turn free directions into fourth-order torsion. There is an exact local perturbation law whenever the marked endpoint coordinates are independently readable from the signed kernel.

Let \(A\) be the base odd-graph adjacency on the \(k\)-subsets of \(2k+1\) slots, \(k\ge2\), and \(S\) the exterior signed adjacency. Write \(G=\operatorname{coker}A\), \(K=\ker S\), and \(f=\operatorname{rank}K\); \(A\) is rationally invertible and the image of \(S\) is primitive by the exterior description. Choose marked endpoint sets \(F\), let \(E:\mathbb Z^F\to\mathbb Z^{\binom{2k+1}{k}}\) be the coordinate inclusion, and flip signs only within \(F\). Then \(S'=S+2ECE^\top\) for an integral signed defect matrix \(C\) on \(F\). In an undirected lift the changes are paired in the symmetric positions. Assume each member of \(F\) has a private \((k-1)\)-subset not contained in any other member of \(F\). Put \(c=\operatorname{rank}_{\mathbb Q}C\).

Then the signed and full-lift answers are:
\[
\operatorname{coker}S'\cong\mathbb Z^{\,f-|F|}\oplus\operatorname{coker}(2C),
\qquad \operatorname{rank}_{\mathbb Z}\operatorname{coker}M'=f-c,
\]
\[
 \big|\operatorname{tors}\operatorname{coker}M'\big|
    =|2G|\cdot4^c\cdot|\operatorname{tors}\operatorname{coker}C|.
\]
At odd primes the full group is the direct sum of the old base primary group and the corresponding primary group of \(\operatorname{coker}C\). At 2 the extension can be nontrivial. For a matching of \(e\) flipped voltages satisfying the private-face condition, \(c=2e\) and \(C\) is unimodular: the full torsion order grows by exactly \(16^e\), while the free rank drops by \(2e\). In particular a single flipped base edge always qualifies, since its endpoints are disjoint \(k\)-sets. For the two-sheet Petersen-to-dodecahedron chart, one such flip changes the cokernel from \(\mathbb Z^4\oplus C_3\) to \(\mathbb Z^2\oplus C_4^2\oplus C_3\) (the explicit representative is checked below). This concerns marked changes of sheet voltage, not arbitrary arc flips of an unmarked graph.

## The signed image changes on a primitive coordinate module

The signed exterior model gives \(K=u_0\wedge\bigwedge^{k-1}\mathbb Z^{2k+1}\), where \(u_0\) is the slot sum. For each private face \(P\) of a member \(A_0\in F\), \(u_0\wedge e_P\) has coordinate \(\pm1\) at \(A_0\) and zero on other marked coordinates. Hence \(E^\top:K\to\mathbb Z^F\) is onto. The left kernel is the same (the signed operator is symmetric or skew according to parity), so these same pairings split the classes of the coordinate vectors \(E e_j\) as a free direct summand in \(\operatorname{coker}S\). The argument keeps the actual marked coordinates, not just their ranks.

Applying \(S'\) to \(K\) produces all of \(2EC\mathbb Z^F\). Subtract that image from the full image of \(S'\) to obtain \(\operatorname{im}S\), and the reverse inclusion follows from the formula for \(S'\). Consequently \(\operatorname{im}S'=\operatorname{im}S+2EC\mathbb Z^F\), which proves the signed presentation. In particular
\[
 K'=\ker S'=\{x\in K:C E^\top x=0\}
\]
has rank \(f-c\): projection of a relation to \(\operatorname{coker}S\) forces \(CE^\top x=0\), after which it forces \(Sx=0\).

## Recovering the full two-sheet cost

Let \(N'\) be the negative-voltage edge matrix after the change, so \(S'=A-2N'\). The integral sheet row/column move gives \(\begin{psmallmatrix}A&N'\\0&S'\end{psmallmatrix}\). Its cokernel surjects onto \(\operatorname{coker}S'\) with finite kernel \(G/\{[Ax/2]:x\in K'\}\), because \(N'x=Ax/2\) on that kernel of the signed operator. The class map \(K\bmod2\to G[2]\) is an isomorphism by the primitive signed kernel and invertibility of \(A\), as in the original sheet calculation. The reduction of \(K'\) embeds in \(K\bmod2\), since the quotient \(K/K'\) is isomorphic to the image of the integral map \(CE^\top\), hence free. Its image in \(G[2]\) has order \(2^{f-c}\), giving finite kernel order \(|2G|2^c\). Projection onto the signed torsion is onto on torsion: a lift of any torsion element has a multiple in the finite kernel, and so is itself torsion. The signed presentation contributes finite order \(2^c|\operatorname{tors}\operatorname{coker}C|\). This proves the full order. At odd primes the rational sheet sum/difference change becomes integral, giving the direct-sum assertion there.

## Replay

The code changes voltages in literal completed-frame lifts for \(k=2,3\), uses the private-face check to include two-edge choices, and compares 36 local matrix calculations at 2, 3, and 5. The representative \(k=2\) single flip has exact binary exponents \(2,2\); the order theorem excludes hidden additional factors and determines its full group.


```js

const mmod=(x,m)=>(x%m+m)%m;
function inverse(a,m){let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("inverse");return x;}
function smith(A,p0,E=10){
 const p=BigInt(p0),M=p**BigInt(E),n=A.length;
 A=A.map(r=>r.map(x=>mmod(BigInt(x),M)));
 const vv=x=>{if(!x)return E;let k=0;while(x%p===0n){x/=p;k++;}return k;},out=[];
 for(let k=0;k<n;k++){
  let e=E,s=k,t=k;
  find:for(let i=k;i<n;i++)for(let j=k;j<n;j++){const c=vv(A[i][j]);if(c<e){e=c;s=i;t=j;}if(!e)break find;}
  if(e===E)return out.concat(Array(n-k).fill(Infinity));
  out.push(e);[A[k],A[s]]=[A[s],A[k]];
  for(let i=0;i<n;i++)[A[i][k],A[i][t]]=[A[i][t],A[i][k]];
  const z=p**BigInt(e),u=inverse(A[k][k]/z,M);
  for(let i=k+1;i<n;i++){
   const c=mmod(A[i][k]/z*u,M);
   if(c)for(let j=k+1;j<n;j++)A[i][j]=mmod(A[i][j]-c*A[k][j],M);
  }
 }
 return out;
}
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
function chart(k){
 const D=1<<(2*k+1),V=Array.from({length:D},(_,x)=>x).filter(x=>pc(x)===k);
 const A=V.map(a=>V.map(b=>+(a&b)===0?1:0));
 const S=V.map((a,i)=>V.map((b,j)=>{
  if(!A[i][j])return 0;
  const z=(D-1)^a^b;let e=0;
  for(let l=1;l<D;l<<=1){
   if(a&l)e+=pc(b&(l-1));
   if(((a|b)&l)&&l>z)e++;
  }
  return e%2?-1:1;
 }));
 return {A,S,V};
}
function lift(A,S){
 const n=A.length;
 return Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>(A[i%n][j%n]+((i<n)===(j<n)?1:-1)*S[i%n][j%n])/2));
}
let checks=0,example;
for(const k of [2,3]){
 const {A,S,V}=chart(k), edges=[];
 for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)if(A[a][b])edges.push([a,b]);
 const original={};
 for(const p of [2,3,5])original[p]=smith(lift(A,S),p);
 for(let i=0;i<Math.min(edges.length,6);i++){
  const set=[edges[i]];
  if(k===3){
   const [a,b]=set[0],other=edges.find(([c,d])=>{const U=[a,b,c,d];return (new Set(U)).size===4&&U.every(x=>{let found=false;for(let z=V[x];z;z&=z-1){const F=V[x]^(z&-z);if(U.every(y=>y===x||(V[y]&F)!==F))found=true;}return found;});});
   if(other&&i%2)set.push(other);
  }
  const W=S.map(row=>[...row]);
  for(const [a,b] of set){W[a][b]*=-1;W[b][a]*=-1;}
  const positives=x=>x.filter(t=>Number.isFinite(t)&&t>0),free=x=>x.filter(t=>t===Infinity).length;
  const sum=x=>positives(x).reduce((a,b)=>a+b,0);
  for(const p of [2,3,5]){
   const F=smith(lift(A,W),p),J=smith(W,p),c=2*set.length;
   if(free(F)!==free(original[p])-c||sum(F)!==sum(original[p])+(p===2?2*c:0)||JSON.stringify(positives(J))!==JSON.stringify(p===2?Array(c).fill(1):[]))throw Error(JSON.stringify({k,set,p,F,J}));
   if(k===2&&i===0&&p===2)example=positives(F);
   checks++;
  }
 }
}
console.log({checks,example});

```
