# Signed Schur ports for two directed contractions

The [one-apex signed cycle repair](https://github.com/eliottcassidy2000/each-problem/commit/31d02f49e6b259f9d2bb02f2bf7117db5b703604) asks whether two contracted roots can be priced with one disjoint-cover bank. Yes: the named two-port matrices suffice, but their off-diagonal round trip is indispensable.

Let D be a loopless digraph with adjacency A, and set B=offdiag(J−Aᵀ). Suppose deleting the named root set R leaves a tournament T on S, with adjacency K. Let Z_S and Z_R be the diagonal matrices of squarefree vertex variables (z_i²=0). Define the two root matrices over the squarefree ring of S by

    P = A_RR + A_RS Z_S (I−K Z_S)^−1 A_SR,
    Q = B_RR − B_RS Z_S (I+K Z_S)^−1 B_SR.

P reads paths between two named roots through internal core vertices, weighting each internal vertex once. Q does the same in the reverse-complement with sign (−1)^l for l internal vertices. For a diagonal port, only a genuine nonempty core excursion contributes (there are no loops).

Let H_T(z) be the squarefree path polynomial with constant 1, i.e. coefficient on a subset is its Hamilton-path count. The exact identity for any number of roots is

    H_D(z) = H_T(z_S) ∏_(r∈R)(1+z_r)
                 det(I+Q Z_R)/det(I−P Z_R).

**Proof.** Start from the determinant-ratio path identity in the one-apex source. Factoring the numerator diagonal in the squarefree ring and transposing principal minors gives ∏(1+z_i)det(I+B Z)/det(I−A Z). Both restrictions A_SS and B_SS equal K. Schur complements produce the displayed P and Q; all denominators have unit constant coefficient. The identical product of the core determinant ratio and its singleton factors gives H_T.

## Two roots, one extra round-trip mark

For R={r,s} write u_r=P_rr+Q_rr, u_s=P_ss+Q_ss. Then

    H(D) = [z_S] H_T(z_S) [(1+u_r)(1+u_s) + P_rs P_sr − Q_rs Q_sr].

This follows by extracting z_r z_s: the inverse determinant contributes P_rr P_ss + P_rs P_sr, and the numerator contributes Q_rr Q_ss − Q_rs Q_sr, along with the cross and singleton terms. The product of diagonal responses counts disjoint separate excursions. The additional signed off-diagonal product is the connected two-root cycle channel. There is no violation of disjointness: in either product, sharing any actual core vertex makes the summand zero.

## A physical witness that diagonal responses are insufficient

Take two disjoint oriented pairs u₁→v₁ and u₂→v₂ in a five-site tournament with remaining site w. For i=1,2 fix v_i→w→u_i. After contracting the two pairs, each apex has a digon with w. The two arcs between the contracted roots are independently adjustable via v₁→u₂ and v₂→u₁. Every affected one-root chart after deleting the other root is identical in the whole family. Yet with zero, one, or two inter-root arcs the resulting Hamilton counts are 2, 4, or 6. The missing information is exactly the round-trip channel. Contraction still counts original Hamilton orders in which both prescribed arcs occur, by expanding the two disjoint named pairs.

Replay: all 8,464 orientations at original orders 4–6 with 0→1 and 2→3 fixed, comparing directly counted paths after physical double contraction against the two-port identity. No positive odd-cycle induction for arbitrary defective digraphs is asserted.

```js
(() => {
let checks=0;
for(let n=4;n<=6;n++){
 const free=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(i===0&&j===1||i===2&&j===3))free.push([i,j]);
 const r=n-4,M=(1<<r)-1,m=n-2;
 const unit=()=>[1,...Array(M).fill(0)],zero=()=>Array(M+1).fill(0);
 const sum=(A,B,s=1)=>A.map((x,i)=>x+s*B[i]);
 const mul=(A,B)=>{const C=zero();for(let i=0;i<=M;i++)for(let j=0;j<=M;j++)if(!(i&j))C[i|j]+=A[i]*B[j];return C;};
 for(let f=0;f<1<<free.length;f++){
 const T=Array.from({length:n},()=>Array(n).fill(0));T[0][1]=T[2][3]=1;
 free.forEach(([i,j],k)=>{T[i][j]=f>>k&1;T[j][i]=1-T[i][j];});
 const heads=[0,2,...Array.from({length:r},(_,i)=>4+i)],tails=[1,3,...heads.slice(2)];
 const A=heads.map((_,i)=>heads.map((v,j)=>i===j?0:T[tails[i]][v]));
 const B=A.map((row,i)=>row.map((_,j)=>i===j?0:1-A[j][i]));
 function ports(D,alt){
 return [0,1].map(i=>[0,1].map(j=>{
 const c=zero();c[0]=D[i][j];
 function walk(k,S,l){if(l)c[S]+=D[k][j]*(alt&&l%2?-1:1);
 for(let z=0;z<r;z++)if(!(S>>z&1)&&D[k][z+2])walk(z+2,S|1<<z,l+1);}
 walk(i,0,0);return c;
 }));
 }
 const a=ports(A,false),b=ports(B,true);
 const ring=sum(mul(sum(unit(),sum(a[0][0],b[0][0])),sum(unit(),sum(a[1][1],b[1][1]))),sum(mul(a[0][1],a[1][0]),mul(b[0][1],b[1][0]),-1));
 const core=unit();function cps(k,S){core[S]++;for(let z=0;z<r;z++)if(!(S>>z&1)&&A[k][z+2])cps(z+2,S|1<<z);}for(let i=0;i<r;i++)cps(i+2,1<<i);
 let direct=0;function dp(i,S){if(S===(1<<m)-1){direct++;return;}for(let z=0;z<m;z++)if(!(S>>z&1)&&A[i][z])dp(z,S|1<<z);}for(let i=0;i<m;i++)dp(i,1<<i);
 if(mul(core,ring)[M]!==direct)throw Error([n,f,direct]);
 checks++;
 }
}
return checks;
})()
```
