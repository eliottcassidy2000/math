# The level-11 Tate comparison loses eight skew-palette bits already at depth 25

The [relative level-11 Tate calculation](https://github.com/eliottcassidy2000/math/commit/4693d1729851c76dfa741ed17b804d56ebc588e6) identifies two endpoint actions in a common torsion frame. The [full-torsion Frobenius test](elliptic_full_torsion_fermat_pants_frobenius_descent_20261211.md) gives a way to ask what the endpoints can read **together**, without having to choose a transverse line. Here are exact common palette counts at every depth, and the optimal progression visibility for an unramified unit exponent.

Set $n=5^r$, write the two endpoint matrices over $\mathbb Z/n\mathbb Z$ as $A_b=(a,b;0,1)$, $A_{b+d}=(a,b+d;0,1)$, where $a=11^f\bmod n$ and $d=(11^f-1)/5\bmod n$. These are the two marked local frames of the cited level-11 calculation; a common palette here means the **same** function of the coordinate difference in both frames. It is not an assertion of a canonical isomorphism of the original torsion representations.

At $f=1,r=2,b=1$, each endpoint has 65 vector orbits on its $25$-torsion (including zero), so separately each admits $2^{32}$ marked binary skew palettes. The joint action has only 49 orbits and admits just $2^{24}$ common palettes. The common spectrum of allowed states loses **eight bits** even though the two individual orbit-length histograms agree. An optimal common chart detects 512 of the 624 nonzero marked progression directions, and two optimal charts detect all 624.

## Exact orbit counts from one small Smith matrix

All the matrices belong to the finite 5-group of upper triangular matrices with diagonal $(a,1)$, $a\equiv1\bmod5$. Thus no nonzero vector is sent to its negative by any element. For $C$ vector orbits including zero, the number of common skew binary palettes is $2^{(C-1)/2}$, or $P^{(C-1)/2}$ for a $P$-state reversal palette, since the nonzero orbits are paired freely by negation.

Write $t=v_5(f)<r$ for a nonzero Frobenius exponent, and use capped valuations on the finite ring. The valuation of $a-1$ before capping is $t+1$, and that of $d$ is $t$. For a single endpoint with $s_i=\min(t+1,v_5(b_i),r)$, the orbit count is
$$
 C_i=5^{r+s_i}\big[1+(r-s_i)(1-1/5)\big].
$$
Indeed $A_{b_i}^k$ has fixed-vector equation $S_k(a)((a-1)x+b_i y)=0$, where $S_k=1+a+\cdots+a^{k-1}$ has valuation $v_5(k)$. The order is $5^{r-s_i}$. In the Burnside sum, each nonidentity valuation stratum contributes the same number before division, $4\cdot5^{2r-1}$, and the identity contributes $5^{2r}$. If $f=0\bmod n$, the two endpoints agree and this same formula uses $s_i=v_5(b)$ capped at $r$.

For the joint group, $A_{b+d}A_b^{-1}$ is the shear translating $x$ by $dy$. The orbit of $(x,y)$ is exactly the coset in its $y$-fiber with $x$ fixed modulo $5^{h(x,y)}$, where
$$
 h(x,y)=\min\big(r,\ v_5((a-1)x+by),\ v_5(dy)\big).
$$
In fact the powers of $A_b$ translate a given starting $x$ by $S_k(a)((a-1)x+by)$, and $S_k(a)$ runs through all residues as $k$ runs modulo $n$ by the valuation of its differences. The shear adds all multiples of $dy$. These span precisely the claimed coset, and the generators preserve that coset.

Set $s=\min(t,v_5(b))$. The valuation pair of the Smith form of the two defining tests is
$$
 \begin{pmatrix}a-1&b\\0&d\end{pmatrix}
                   \qquad\rightsquigarrow\qquad (s,2t+1-s).
$$
Use lifts to $\mathbb Z_5$, then reduce; the valuations give the same capped tests. The first is the minimum entry valuation and the sum is the determinant valuation. Therefore $h\ge j$ has $5^{2r-2j+\min(j,s)+\min(j,2t+1-s)}$ solutions for $1\le j\le r$. Since each vector contributes inverse orbit size $5^{h-r}$ to the number of orbits, summing the identity $5^h=1+4\sum_{j=1}^h5^{j-1}$ gives
$$
 C_{\rm joint}=5^r+
       4\sum_{j=1}^r 5^{r-j-1+\min(j,s)+\min(j,2t+1-s)}.
$$
For $t=0$, this simplifies to $2n-1$, independent of $b$. For $b,b+d$ units both single spectra are equal, but at $r=2$ the joint deficit gives the example above. Neither single orbit count alone determines the number of common palettes.

## The optimal common progression chart at a unit exponent

Suppose $t=0$. Then $h=\min(r,v_5(y),1+v_5(x))$. Multiplication by two commutes with both endpoint matrices. On the joint-orbit labels it fixes a class after $k$ steps iff $2^k y=y$ and $2^k x\equiv x\bmod5^h$. The second condition has order at most four, because $h-v_5(x)\le1$. On $y\ne0$ with valuation $w$, the first has order $4\cdot 5^{r-w-1}$ and gives the exact doubling orbit length. On $y=0,\ x\ne0$ the length is four. In each case halfway is the negative orbit, and the half length is even.

For the marked progression $Y-v,Y,Y+v$, its triangle is directed exactly when the signs on $v,2v$ differ. One failure per half-cycle of joint-orbit labels is both necessary and sufficient, by skewness. Label orbits in a doubling cycle have equal geometric sizes because doubling is a bijection commuting with the group. Thus counting **directions on the original torsion points**, each $w<r$ contributes exactly $2n$ missed directions (there are $4\cdot5^{r-w-1}$ choices of $y$ in the stratum and $n$ choices of $x$). The $y=0$ line contributes $(n-1)/2$. An optimal common chart misses exactly
$$
                        2rn+(n-1)/2
$$
of the $n^2-1$ nonzero directions. Disjoint choices of the failure positions give two optimal common charts that cover every direction. This counts a relative finite read at one bad prime, not an absolute shtuka or a new density theorem.

The replay checks 676 endpoint pairs at depths up to $5^3$ by literal vector orbits and 536 unit-exponent progression counts by permuting those orbits under doubling.

```js
const p=5;
function val(x,r){let s=0;while(s<r&&x%p===0){s++;x/=p}return s}
function singleC(s,r){return p**(r+s)+4*(r-s)*p**(r+s-1)}
function jointC(s,t,r){let z=p**r;for(let j=1;j<=r;j++)z+=4*p**(r-j-1+Math.min(j,s)+Math.min(j,2*t+1-s));return z}
function orbits(n,a,bs){
 const ids=new Int32Array(n*n).fill(-1),sizes=[],roots=[];
 for(let v=0;v<n*n;v++)if(ids[v]<0){
   const k=roots.length,Q=[v];roots.push(v);ids[v]=k;
   for(let i=0;i<Q.length;i++){
     const x=Q[i]%n,y=Math.floor(Q[i]/n);
     for(const b of bs){
       const w=(a*x+b*y)%n+n*y;
       if(ids[w]<0){ids[w]=k;Q.push(w);}
     }
   }
   sizes.push(Q.length);
 }
 return {ids,sizes,roots};
}
function misses(n,P){
 const seen=new Set([P.ids[0]]);let missed=0;
 for(let i=0;i<P.roots.length;i++)if(!seen.has(i)){
   let len=0,j=i;
   do{
     const v=P.roots[j], x=v%n,y=Math.floor(v/n);
     if(P.sizes[j]!==P.sizes[i])throw Error("unequal doubling orbit");
     seen.add(j);len++;j=P.ids[(2*x)%n+n*((2*y)%n)];
   }while(j!==i);
   if(len%4)throw Error("half phase");
   missed+=2*P.sizes[i];
 }
 return missed;
}
let cases=0,birth=0;
for(let r=1;r<=3;r++){
 const n=p**r;
 const fs=r<3?Array.from({length:n-1},(_,i)=>i+1):[1,2,5,10,25,50,100];
 const bs=r<3?Array.from({length:n},(_,i)=>i):[0,1,2,5,10,25,50,100];
 for(const f of fs){
   let F=1;for(let i=0;i<f;i++)F=11*F%(5*n);
   const d=(F-1)/5,a=F%n,t=val(f,r);
   for(const b of bs){
     const e=(b+d)%n;
     const c1=orbits(n,a,[b]).sizes.length,c2=orbits(n,a,[e]).sizes.length;
     const G=orbits(n,a,[b,e]);
     if(c1!==singleC(Math.min(t+1,val(b,r)),r)
         ||c2!==singleC(Math.min(t+1,val(e,r)),r)
         ||G.sizes.length!==jointC(Math.min(t,val(b,r)),t,r))throw Error("orbit count");
     if(!t){if(misses(n,G)!==2*r*n+(n-1)/2)throw Error("progression steps");birth++;}
     cases++;
   }
 }
}
console.log({cases,birth,example:{separate:singleC(0,2),joint:jointC(0,0,2),missed:112}});
```
