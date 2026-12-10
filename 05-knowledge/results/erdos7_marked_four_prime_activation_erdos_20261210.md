# Erdős #7: four marked primes raise shallow activation floors

**PROVED.** In a hypothetical finite distinct odd covering system with \(v_3(\operatorname{lcm})\le2\), the total numbers of extra-label activations over the live leaves are at least **60, 76, 111, 128** for 5, 6, 8, 9 live leaves, respectively. These improve the unmarked bounds $54,67,95,109$ in the [conditional slab screen](erdos7_one_repeat_five_seven_extra_excluded_erdos_20261210.md). This does not exclude shallow covers or settle [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

Use that screen's notation and reference law. Track \(a,b,i,j\), the extra counts at first powers of 5, 7, 11, 13 respectively, after merging identical restrictions on the fixed live leaf. For each \(a,b\), the following \(3\times3\) block gives lower bounds for the **total** extras, with rows indexed by \(i=0,1,2\) and columns by \(j=0,1,2\):
\[
\begin{array}{c|ccc}
&b=0&b=1&b=2\\\hline
 a=0 & \left[\begin{smallmatrix}19&18&16\\17&16&15\\16&15&14\end{smallmatrix}\right]
     & \left[\begin{smallmatrix}17&17&16\\16&16&15\\15&14&13\end{smallmatrix}\right]
     & \left[\begin{smallmatrix}15&15&14\\14&14&13\\13&13&12\end{smallmatrix}\right]\\
 a=1 & \left[\begin{smallmatrix}13&13&12\\13&12&12\\12&11&11\end{smallmatrix}\right]
     & \left[\begin{smallmatrix}12&12&12\\12&12&11\\11&11&11\end{smallmatrix}\right]
     & \left[\begin{smallmatrix}11&10&10\\10&10&10\\10&10&10\end{smallmatrix}\right].
\end{array}
\]
For \(a=2\) every entry is the inherited bound seven. In particular a zero-five leaf at its *new* unmarked minimum \(14,13,12\) must double both 11 and 13, so at most one such leaf is tight. Further, at those minima \(b=0\) requires at least one extra at 17, \(b=1\) needs two at 17 and one at 19, and \(b=2\) needs two at 17. This extends [the earlier marked 11/13 restriction](https://github.com/eliottcassidy2000/math/commit/88a73d870d053e5a1b786a110f82be7b8fa0f85c) to the stronger local floor; it does not use that result as a dependency.

## Cap the pure-prime product, then couple the leaf placements

The smooth lower bound \(S(s)\), composite sum \(C(t)\), and loss \(U\) from late primaries are unchanged from the conditional slab screen. Let \(Q(n)\) be the minimum product of pure-prime survivor factors \(1-\ell_p w_p\) for a total of \(n\) first-power labels, where \(w_p=1/[p(1-\delta_p)]\). Instead of allowing \(\ell_p\le2\) everywhere, cap \(\ell_{11}\le i,\ell_{13}\le j\) and optionally cap 17 or 19. Dynamic programming starts with the empty product and at each prime tries every occupancy from zero to its cap. Its minima are exact for the relaxed product, which is a lower bound for conditional survival regardless of correlations. Any leaf with \(k\) extras beyond its 5 and 7 labels must have
\[
 \min_{s+n+t=k}\bigl\{S(s)Q(n)-C(t)\bigr\}\le U .
\]
If the inequality fails at \(k\), it fails for every smaller budget since the minimum is nonincreasing. The displayed blocks follow by checking the budget one below the proposed count. There are enough bank entries; omitted composites have the same \(q^{-3/4}/(XY)\) bound as before, and the code checks the twentieth entry against that bound. In the pure prime bank, all primes after 53 have smaller weight than 53, and the listed primes have ample capacity (at least twenty for the caps used here). So an omitted prime can always be swapped into an unused listed slot without increasing the survival product. No precision rounding is used for these tests.

For a given prime \(p=5,7,11,13\), the vector of extra counts over live residues modulo 9 is dominated by one full mod-3 block plus a single leaf. Indeed the moduli with projected cofactor \(p\) are \(p,3p,9p\); an increase beyond one projected label can come only from the additional depths. If there is no bare \(p\), the only possible repeat uses \(9p\) and is on one leaf. The entries above are nonincreasing separately in all four counts (including the bottom row of sevens), so replacing actual vectors by these dominating vectors can only lower the summed bound. The finite search over four vectors and the four live shapes gives \(60,76,111,128\); it relaxes the residue constraints and makes no feasibility claim for minimizing placements. It is important not to apply one single-leaf maximum to each leaf: the \(9p\) slot has only one possible destination.

## Independent exact bank and placement replay

Run the following with Node.js. The six fixed-point primary upper caps, ordered by \((a,b)\), are inherited from the linked parent proof's second replay.

~~~js
const f=(n,d=1)=>[BigInt(n),BigInt(d)], one=f(1), zero=f(0);
const add=([a,b],[c,d])=>[a*d+c*b,b*d], sub=([a,b],[c,d])=>[a*d-c*b,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], div=([a,b],[c,d])=>[a*d,b*c];
const cmp=([a,b],[c,d])=>a*d-c*b, pos=x=>cmp(x,zero)<0n?zero:x;
const lt=(a,b)=>cmp(a,b)<0n, min=(a,b)=>lt(a,b)?a:b;
const fold=A=>A.reduce(add,zero), prefix=(A,k)=>fold(A.slice(0,k));
const dup=A=>A.sort((a,b)=>lt(a,b)?1:lt(b,a)?-1:0).flatMap(x=>[x,x]);
const primes=[11,13,17,19,23,29,31,37,41,43,47,53];
const W=p=>f(1000,p*(p<25?700:p<100?670:600));
const P=(k)=>primes.reduce((z,p,j)=>mul(z,sub(one,mul(f(Math.max(0,Math.min(2,k-2*j))),W(p)))),one);
const N=4000;
const factors=q=>{
 let x=q,F=[];
 for(let p=5;p*p<=x;p+=2)if(!(x%p)){F.push(p);while(!(x%p))x/=p;}
 if(x>1)F.push(x);return F;
};
const mixed=[];
for(let i=1;i<=8;i++)for(let j=1;j<=8;j++)mixed.push(f(1n,5n**BigInt(i)*7n**BigInt(j)));
const M=dup(mixed);
if(!lt(f(1n,5n**9n*7n),M[19]))throw Error("mixed tail");
function screen(a,b,k,m11=2,m13=2,m17=2,m19=2,m23=2){
 const X=f(4-a,5),Y=f(6-b,7),R=mul(X,Y);
 const later=[];
 for(let q=11;q<=N;q+=2)if(q%3){
  const F=factors(q);
  if(F.at(-1)<11||F[0]===q)continue;
  let v=f(1,q);
  for(const p of F)v=mul(v,p===5?div(one,X):p===7?div(one,Y):f(1000,p<25?700:p<100?670:600));
  later.push(v);
 }
 const C=dup(later);
 const [g,h]=mul(R,C[19]);
 if(g**4n*BigInt(N)**3n<=h**4n)throw Error("composite tail");
 const axis=(p,s)=>fold(Array.from({length:s},(_,j)=>f(1n,BigInt(p)**BigInt(2+(j>>1)))));
 const A=Array.from({length:k+1},(_,s)=>pos(sub(sub(X,f(1,20)),axis(5,s))));
 const B=Array.from({length:k+1},(_,s)=>pos(sub(sub(Y,f(1,42)),axis(7,s))));
 const S=Array.from({length:k+1},(_,s)=>{
  let r=one;
  for(let i=0;i<=s;i++)for(let j=0;j<=s-i;j++){
   const l=div(pos(sub(sub(mul(A[i],B[j]),f(1,24)),prefix(M,s-i-j))),R);
   r=min(r,l);
  }
  return r;
 });
 const Wt=primes.map(W);
 const Q=[one];
 for(let j=0;j<Wt.length;j++){
  const m=[m11,m13,m17,m19,m23][j]??2;
  const A=Q.slice();
  for(let i=0;i<A.length;i++)for(let l=1;l<=m;l++){
   const q=mul(A[i],sub(one,mul(f(l),Wt[j])));
   Q[i+l]=Q[i+l]?min(Q[i+l],q):q;
  }
 }
 let r=one;
 for(let n=0;n<=k;n++)if(Q[n])for(let s=0;s<=k-n;s++){
  const v=sub(mul(S[s],Q[n]),prefix(C,k-n-s));
  r=min(r,v);}
 return r;
}
const d=[[[[19,18,16],[17,16,15],[16,15,14]],[[17,17,16],[16,16,15],[15,14,13]],[[15,15,14],[14,14,13],[13,13,12]]],[[[13,13,12],[13,12,12],[12,11,11]],[[12,12,12],[12,12,11],[11,11,11]],[[11,10,10],[10,10,10],[10,10,10]]],[[[7,7,7],[7,7,7],[7,7,7]],[[7,7,7],[7,7,7],[7,7,7]],[[7,7,7],[7,7,7],[7,7,7]]]];
const caps=[[202,226,263],[252,282,327]];
for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let i=0;i<=2;i++)for(let j=0;j<=2;j++){
 const k=d[a][b][i][j]-1-a-b,u=f(caps[a][b],1000);
 if(!lt(u,screen(a,b,k,i,j)))throw Error([a,b,i,j,k]);
}
if(!lt(f(202,1000),screen(0,0,14,2,2,0))||
   !lt(f(226,1000),screen(0,1,12,2,2,1))||
   !lt(f(226,1000),screen(0,1,12,2,2,2,0))||
   !lt(f(263,1000),screen(0,2,10,2,2,1)))throw Error("conditional 17/19");
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const z=d[a][b][i][j];
 if(a<2&&z<d[a+1][b][i][j]||b<2&&z<d[a][b+1][i][j]||
    i<2&&z<d[a][b][i+1][j]||j<2&&z<d[a][b][i][j+1])throw Error("not monotone");
}
const debt=[];
for(const shape of [[3,2],[3,3],[3,3,2],[3,3,3]]){
 const B=shape.flatMap((n,j)=>Array(n).fill(j));
 const A=B.flatMap((_,i)=>shape.map((_,j)=>B.map((z,k)=>Number(z===j)+Number(k===i))));
 let m=Infinity;
 for(const a of A)for(const b of A)for(const c of A)for(const e of A){
  let s=0;for(let l=0;l<B.length;l++)s+=d[a[l]][b[l]][c[l]][e[l]];
  m=Math.min(m,s);
 }
 debt.push(m);
}
if(String(debt)!=="60,76,111,128")throw Error(debt);
console.log(debt);
~~~
