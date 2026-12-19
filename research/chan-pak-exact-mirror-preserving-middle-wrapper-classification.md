# Exact criterion for preserving the mirror count under middle substitution

Let T be an odd self-converse tournament with an involutive anti-automorphism fixing c. For each pair i, name its members a_i→c→b_i. Thus the mirror interchanges a_i and b_i, the A shore points to c, and c points to B. Let T[C] substitute a nonempty odd self-converse tournament C for c; all outside vertices see the whole C as they saw c. Write f for literal reversal-and-mirror-fixed Hamiltonian paths, not automorphism classes.

**For every C of order at least three,**

    f(T[C]) = f(T) f(C)
    if and only if no cross arc b_i→a_j has i≠j.

In the nontrivial direction there is a quantitative surplus. If r=(|C|−1)/2 and H denotes ordinary Hamiltonian path count, then

    f(T[C]) ≥ f(T) f(C) + r f(C) Σ_(b_i→a_j, i≠j) H(A−{a_i,a_j}).

This tests exactly when a middle-substitution gadget can preserve a fixed mirrored count, not just its parity.

## Split paths prove necessity

The paths in which C occurs contiguously are exactly the products of a fixed path of T and a fixed path of C, by contraction. For a nonmatching backward cross arc b_i→a_j, fix a Hamiltonian path of A−{a_i,a_j}, and take any mirrored path inside C. Read a nonempty prefix of its first r vertices, then insert b_i,a_j, then read the rest of that half and its center. Precede this by the chosen A-path, and reflect the whole half to finish. The joins are legal: A enters C, C exits to b_i, b_i points to a_j, and a_j enters C again. Every outer pair has one representative in the half, and it reaches the uniquely fixed vertex of C.

The split is recoverable from the final path: b_i is its sole B representative before the center, its successor identifies j, and the two visits to C reveal the chosen prefix length and the chosen mirrored C path. These paths are disjoint from the contiguous ones. Every tournament, including the empty tournament by convention, has a Hamiltonian path; and f(C)>0 by Rédei's odd-count theorem paired under the mirror involution. Hence any nonmatching backward cross arc forces strict growth.

Conversely, a backward matching arc b_i→a_i is fixed as a directed edge under the anti-involution. A mirror-fixed odd-order path cannot traverse such an edge, since no edge position is fixed under reversal of an odd vertex list. With no other backward arcs, its block sequence must be A,C,B. Thus all mirror-fixed paths are contiguous and f(T[C])=H(A)f(C).

## A structural ternary obstruction for exact-one wrappers

If a **strong** singleton-middle template preserves exactly f(C) for a nontrivial odd middle, the theorem forces f(T)=H(A)=1. Then A is transitive: an odd directed triangle contributes two extra Hamilton paths in the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569), and a tournament without a directed triangle is transitive. Its first vertex a₁ has no incoming arc except possibly b₁→a₁. Strongness forces that reversal, so the substituted board has the form a₁→D→b₁→a₁ for an odd middle D. By the [outer-return modulus-three law](https://github.com/eliottcassidy2000/math/blob/d373da067daca2b56207e9e6fc7b6167248cb2a0/research/erdos-chan-pak-outer-return-mod-three-prime-obstruction.md), its full path count is divisible by three.

This is stronger in scope than checking a prescribed transitive-return template: **every** strong self-converse single-center substitution that preserves the exact-one count must belong to that restricted geometry. In particular, a strong single-center wrapper cannot preserve an arbitrary nontrivial odd core's mirror count exactly and give a new prime full count. If the output has more than three vertices then its full count is greater than three: the outer-return formula contains the two-path-cover count of D, which is at least 2^|D| because all bipartitions admit two directed paths. This does not rule out [fixed nonsingleton-shore lifts](https://github.com/eliottcassidy2000/math/blob/0ee081c7ef4b4422f69e6e6de1435973f5ea08eb/research/chan-pak-strong-mirror-lifts-all-odd-residues.md) with another prescribed mirror count, or other ways of compensating for new split paths.

## Replay

Inflate the fixed point of every labelled self-converse template of orders 3, 5 and 7 by a transitive triple. Check the disjoint-construction lower bound and the exact equality characterization against direct path counts. The 210 strong exact-one templates with no backward nonmatching arc also check the divisibility of the full count.

```js
function count(T,root=-1){
 const n=T.length,F=(1<<n)-1,D=new Float64Array((1<<n)*n),H=new Float64Array(F+1);H[0]=+(root<0);
 for(let i=0;i<n;i++)if(root<0||root===i)D[(1<<i)*n+i]=1;
 for(let S=1;S<=F;S++)for(let i=0;i<n;i++){let b=D[S*n+i];if(!b)continue;H[S]+=b;for(let j=0;j<n;j++)if(!(S>>j&1)&&T[i][j])D[(S|1<<j)*n+j]+=b}
 return H;
}
const make=(n,k)=>{let d=0;const U=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){U[i][j]=(k>>d++)&1;U[j][i]=1-U[i][j]}return U};
function fold(T,u){const n=T.length,fix=u.findIndex((x,i)=>x===i),P=u.flatMap((x,i)=>i<x?[i]:[]);let z=0;
 function run(M,last){if(M===(1<<P.length)-1){if(last<0||T[last][fix])z++;return}
 for(let i=0;i<P.length;i++)if(!(M>>i&1))for(const v of [P[i],u[P[i]]])if(last<0||T[last][v])run(M|1<<i,v)}
 run(0,-1);return z;
}
function mid(m,core,v){
 const n=m.length,c=core.length,N=2*n+c;const X=Array.from({length:N},()=>Array(N).fill(0));const a=i=>i<n?0:i<n+c?1:2;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const s=a(i),t=a(j),b=s!==t?+(i!==v||j!==n+c+v):s===0?m[i][j]:s===1?core[i-n][j-n]:m[j-n-c][i-n-c];X[i][j]=b;X[j][i]=1-b;
 }
 return X;
}
function reach(T,i){let M=1<<i;for(let n=0;n<T.length;n++)for(let u=0;u<T.length;u++)if(M>>u&1)for(let v=0;v<T.length;v++)if(T[u][v])M|=1<<v;return M===(1<<T.length)-1;}
function antiBank(n){
 const a=Array.from({length:n},(_,i)=>i===n-1?i:i^1),init=()=>Array.from({length:n},()=>Array(n).fill(-1));
 const Q=init(),E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Q[i][j]<0){
  E.push([i,j]);Q[i][j]=Q[j][i]=Q[a[j]][a[i]]=Q[a[i]][a[j]]=0;
 }
 return {a,make(k){const C=init();
  for(let x=0;x<E.length;x++){let [i,j]=E[x],b=k>>x&1;C[i][j]=C[a[j]][a[i]]=b;C[j][i]=C[a[i]][a[j]]=1-b}
  return C;}};
}
function inflate(T){
 const m=T.length-1,n=m+3,alpha=Array.from({length:n},(_,i)=>i<m?i^1:2*m+2-i);
 const C=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<m&&j<m?T[i][j]:i<m?T[i][m]:j<m?T[m][j]:i<j)));
 return {C,alpha};
}
let counts=[0,0,0],strongRigid=0;
for(let r=1;r<=3;r++){
 const n=2*r+1,c=n-1,{a,make}=antiBank(n); 
 for(let mask=0;mask<1<<(r*(r+1));mask++){
  const T=make(mask),start=[],end=[];for(let i=0;i<c;i++)if(T[i][c]){start.push(i);end.push(a[i])}
  const A=start.map(i=>start.map(j=>T[i][j]));
  let lower=0,nb=0;
  for(let i=0;i<r;i++)for(let j=0;j<r;j++)if(i!==j&&T[end[i]][start[j]]){
   const rest=Array.from({length:r},(_,v)=>v).filter(v=>v!==i&&v!==j);
   lower+=count(rest.map(i=>rest.map(j=>A[i][j]))).at(-1);nb++;
  }
  const f=fold(T,a),{C,alpha}=inflate(T),F=fold(C,alpha);
  if(F-f<lower||(!nb&&F!==f)||((F===f)!==!nb))throw Error(JSON.stringify({r,mask,f,F,lower}));
  if(!nb&&f===1&&T.every((_,i)=>reach(T,i))){
   strongRigid++;
   const H=count(C).at(-1);
   if(H%3!==0||H<9)throw Error("mod 3");
  }
  counts[r-1]++;
 }
}
if(String(counts)!=="4,64,4096"||strongRigid!==210)throw Error(JSON.stringify({counts,strongRigid}));
```
