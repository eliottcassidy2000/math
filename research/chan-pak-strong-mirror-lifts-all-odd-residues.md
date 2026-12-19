# A middle tournament gives every odd residue without changing the mirror-fixed count

For every tournament U with h directed Hamiltonian paths there are strong self-converse lifts with **exactly h literal mirror-fixed Hamiltonian paths**, whose **full** counts hit all four odd residue classes modulo eight. The construction uses two copies of the shore and at most seven middle vertices. This removes a residue obstruction without proving coverage of individual [Chan–Pak targets](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## One bridge, an arbitrary middle tournament

Take three blocks A, C, B in that order. The A shore is U, the B shore is the converse of U, and all arcs between blocks point forward except one reversed arc from the marked vertex v_B to its mate v_A. Choose v in the source strongly connected component of U, so v can reach every shore vertex. Let P(X) count Hamiltonian paths of an induced block X with P(empty)=1. Put

    h = P(U),
    L_v = sum over X containing v of (paths in U[X] starting at v) · P(U−X),
    K(C) = sum over Y⊆C of P(C[Y]) · P(C−Y).

The full count is

    H = P(C) h² + K(C) L_v².

Without the bridge every path traverses A,C,B in that order, and none needs the deleted forward arc because C is nonempty. With the bridge the sequence of blocks is

    A₀, C₀, B₀, (reverse bridge), A₁, C₁, B₁,

where B₀ ends at v_B and A₁ starts at v_A. The other blocks may be empty. Each of C₀ and C₁ is one contiguous directed path: outside the bridge the blocks can only be traversed forward. A split of A contributes L_v, and reversing the order within each B path gives the same L_v there. All cross seams in such a list are legal: the only changed cross arc is used at the bridge itself, not read at another seam. The middle split contributes K(C). This proves the product formula. Since v can reach all of U, every A vertex can reach C, then B; every B vertex can reach v_B and hence v_A and every A vertex. Thus the result is strong.

If C is odd and self-converse, reflect A and B into one another and use the given anti-involution of C. The bridge is setwise fixed by reflection. In an odd-order Hamiltonian path no edge position is fixed by reversal, so a literal mirror-fixed path **cannot** use the bridge. Such a path is determined by an arbitrary A path and a mirror-fixed C path. In particular if C has one mirror-fixed path, the lift has exactly h. This extends the [single-middle-vertex formula](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md), where P(C)=1 and K(C)=2. With a transitive odd middle of t vertices, these coefficients are 1 and 2^t; by themselves they leave the full count in residues 1 or 3 modulo eight.

## A five-board residue bank

The five middle blocks below each have one mirror-fixed path. Index vertices from zero, pair consecutive vertices, and fix the last; the bit-mask convention is implemented in the replay.

| Middle order | Mask | P(C) | K(C) | H mod 8 if L_v even | H mod 8 if L_v odd |
|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 1 | 8 | 1 | 1 |
| 5 | 3 | 3 | 48 | 3 | 3 |
| 7 | 65 | 93 | 1140 | 5 | 1 |
| 7 | 201 | 15 | 432 | 7 | 7 |
| 5 | 1 | 9 | 84 | 1 | 5 |

All path counts h are odd by Rédei's theorem, so h²≡1 modulo eight. The table therefore covers every odd residue for **either** parity of L_v. Seven is necessary as a uniform maximum middle size *within this one-bridge construction and one-fixed-middle-path condition*: the complete order 1, 3 and 5 scans leave out P(C)≡5 mod 8, and every K(C) is even by complement pairing of middle subsets. Thus for any even L_v the L_v² term vanishes modulo eight and no smaller odd middle can reach residue 5. An even L_v already occurs for the transitive two-vertex shore rooted at its source.

The construction changes the full count while preserving an arbitrary already-realized mirror count. It does not prescribe the full integer h or establish that all sufficiently large odd full counts occur.

## Every dyadic modulus, still with exactly h mirror-fixed paths

The [nested odd middle families](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) strengthen the residue claim from mod 8 to **every power of two, for any fixed shore U and the same mirror-fixed count h**. In this paragraph the middle size can grow. Use either of the nested middle families C_n, each having exactly one mirror-fixed path. Write H_n=P(C_n). A step in that family is precisely the singleton-shore bridge wrap, so the product formula gives

    K(C_n) = H_(n+1) − H_n.

For the fixed, possibly nonsingleton shore U our lifts therefore have full counts

    W_n = h² H_n + L_v² (H_(n+1) − H_n).

On the stabilized part modulo 2^s, the two middle families run through the two respective classes 1 and 3 modulo 4, with exact distance law v₂(H_(n+d)−H_n)=2+v₂(d) whenever this is below s. For such a d, apply the distance law both at n and at n+1. The difference of those two increments is divisible by one more factor of two, since their normalized leading coefficients are both odd. Consequently

    v₂(W_(n+d)−W_n)=2+v₂(d)      whenever 2+v₂(d)<s:

the first term has that exact valuation (h is odd), and the second has higher valuation. The period 2^(s−2) modulo 2^s is inherited from H. The W_n therefore run without repeats through the same class modulo 4 in one such period, since H_(n+1)−H_n≡0 mod 4. Together the two middle families cover every odd class modulo 2^s, with the shore and the exact mirror-fixed count held fixed. The finite mod-eight bank above remains useful for its uniform seven-vertex cap and sharp size claim.

## Replay

The recurrence counts paths by used subset and endpoint; a designated start gives the L_v register. The mirror replay enumerates one representative from each pair and verifies the seam to the unique central vertex. All 835 rooted shore-and-middle lifts through four labeled shore vertices are checked directly, as are the middle-block spectra.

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
const table=[[3,0,1,8],[5,3,3,48],[7,65,93,1140],[7,201,15,432],[5,1,9,84]];
let checks=0;
for(const [t,b,hc,kc] of table){
 const g=antiBank(t),C=g.make(b),z=count(C),F=z.length-1;
 if(z[F]!==hc||z.reduce((s,x,i)=>s+x*z[F^i],0)!==kc||fold(C,g.a)!==1)throw Error("central bank");
 for(let n=1;n<=4;n++)for(let mask=0;mask<1<<(n*(n-1)/2);mask++){
  const U=make(n,mask),H=count(U),M=H.length-1,h=H[M];
  for(let v=0;v<n;v++)if(reach(U,v)){
   const Y=count(U,v),L=Y.reduce((s,x,i)=>s+x*H[M^i],0),T=mid(U,C,v);
   const a=Array.from({length:T.length},(_,i)=>i<n?i+n+t:i<n+t?n+g.a[i-n]:i-n-t);
   if(!T.every((r,i)=>r.every((b,j)=>i===j||b===T[a[j]][a[i]]))||
      T.some((_,i)=>!reach(T,i))||count(T).at(-1)!==hc*h*h+kc*L*L||fold(T,a)!==h)
      throw Error(JSON.stringify({n,mask,t,b,v,h,L}));
   checks++;
  }
 }
}

if(checks!==835)throw Error("lift total");
for(const t of [1,3,5,7]){
 const g=antiBank(t),m=(t-1)/2,Q=1<<(m*(m+1)),r=new Set(),s=new Set();
 for(let b=0;b<Q;b++){const C=g.make(b);if(fold(C,g.a)!==1)continue;
  const H=count(C),F=H.length-1,K=H.reduce((l,x,i)=>l+x*H[F^i],0);
  r.add(H[F]%8);s.add((H[F]+K)%8);
 }
 const expected={1:["1","3"],3:["1,3","1,7"],5:["1,3,7","1,3,5"],7:["1,3,5,7","1,3,5,7"]}[t];
 if([...r].sort().join()!==expected[0]||[...s].sort().join()!==expected[1])throw Error("spectrum "+t);
}
```
