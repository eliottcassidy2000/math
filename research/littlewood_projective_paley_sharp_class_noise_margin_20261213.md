# A sharp noise margin for the projective Paley class board

[Quadratic class readout](https://github.com/eliottcassidy2000/math/blob/4b4c9f68339961a2014a34dd95ac030b55911f9e/research/littlewood_projective_paley_full_class_quadratic_register_20261212.md) tells us that distinct conjugacy classes give distinct lifted boards. The [coefficient-conditioning theorem](https://github.com/eliottcassidy2000/translations/commit/9fc616b96628ffc045ce86edf8abd4256ef51e34) prices a single requested class function. There is also a sharp geometric answer for recovering the class itself.

Let $q\equiv3\bmod4$, $q\ge11$. In the projective Paley frame for $G=\mathrm{PSL}_2(q)$, let $U(g)=M_g\otimes M_g$, and average it under conjugation by $U(G)$ to get a board $Z_g$. In the Hilbert–Schmidt norm the **minimum distance between different class boards** is
\[
 \min_{[g]\ne[h]}\|Z_g-Z_h\|_{\rm HS}
   =\sqrt{\frac{2(q-1)}{q+1}}.
\]
Every pair of distinct split semisimple classes attains the minimum, and no other pairs do. In particular it is $\sqrt{5/3}$ for the full projective frame with $q=11$. Nearest-board decoding after averaging is guaranteed under adversarial Hilbert–Schmidt error strictly below half this distance; the midpoint between two closest boards makes this radius sharp for the averaged data. This is not a sharp statement about noise on the original signed matrix before tensoring.

## Proof

For an irreducible character $\chi$ let $d_\chi$ and $m_\chi$ be its dimension and multiplicity in $U$. By Schur averaging, the $\chi$-block of $Z_g$ is $(\chi(g)/d_\chi)I$ on its $m_\chi$ copies. Thus
\[
 \|Z_g-Z_h\|_{\rm HS}^2
 =\sum_\chi\frac{m_\chi}{d_\chi}|\chi(g)-\chi(h)|^2 .
\]
The tensor-square multiplicities from the split torus and the diagonal orbit give ratios $2,4/q,2/(q+1),2/(q-1),2/(q-1)$ for the trivial, Steinberg, principal, cuspidal and half-degree cuspidal families respectively. The trivial difference vanishes. For different conjugacy classes, character-column orthogonality gives
\[
 \sum_\chi|\chi(g)-\chi(h)|^2=|C_G(g)|+|C_G(h)|.
\]
The least nontrivial ratio is $2/(q+1)$. The least centralizer order is $(q-1)/2$, occurring exactly on the nonidentity split classes: a regular split element has a split torus centralizer, ordinary nonsplit elements have order $(q+1)/2$ centralizers (twice that for the projective involution), and a nonidentity unipotent has centralizer order $q$. This proves the distance lower bound.

There are at least two distinct split classes because a split torus has odd order $(q-1)/2\ge5$, and split classes fuse its nonidentity elements only by inversion. On two such classes the trivial and Steinberg characters agree, and the cuspidal and half-degree characters vanish on both. Only principal characters vary, all with the minimum ratio. Both inequalities are equalities, proving the characterization of closest pairs.

Finally, conjugation averaging is an orthogonal projection, so it cannot amplify any error supplied in the lifted board. The triangle inequality gives the stated decoding guarantee and the midpoint gives the worst-case ambiguity. As a different normalization, scaling the $\chi$-blocks by $\sqrt{d_\chi/m_\chi}$ makes the class boards orthogonal, with squared norms exactly their centralizer orders; this is character-column orthogonality written as a change of coordinates on the squared frame.


## Small-prime checks

There is also an entirely table-free method for small primes. From the projective permutation representation the inner product is the average of $F(g^{-1}x)^2$ over $x$ in the conjugacy class of $h$, where $F$ counts fixed roots. Enumerating determinant-one matrices modulo signs yields squared minimum 6 at $q=3$ (the two order-three classes) and $269/84$ at $q=7$ (the order-three and order-four classes). At $q=11$ the same replay gives $5/3$ with the two split order-five classes, as predicted. The minimization uses exact fractions.

```js
const verify = p=>{
const m=x=>(x%p+p)%p, inv=x=>Array.from({length:p-1},(_,i)=>i+1).find(y=>m(x*y)===1);
const mul=([a,b,c,d],[e,f,g,h])=>[m(a*e+b*g),m(a*f+b*h),m(c*e+d*g),m(c*f+d*h)],cn=x=>x.find(y=>y)>(p-1)/2?x.map(y=>m(-y)):x,iv=([a,b,c,d])=>[d,m(-b),m(-c),a],key=x=>cn(x).join(),I=[1,0,0,1],gens=[[0,p-1,1,0],[1,1,0,1]];
const G=[I], todo=new Set([I.join()]);for(const x of G)for(const a of gens){const y=cn(mul(x,a)),k=key(y);if(!todo.has(k)){todo.add(k);G.push(y);}}
const order=g=>{let x=g,k=1;while(key(x)!==I.join()){x=mul(x,g);k++;}return k;},P=Array.from({length:p+1},(_,i)=>i),ve=x=>x===p?[1,0]:[x,1],F=g=>P.filter(x=>{const [u,v]=ve(x),[a,b,c,d]=g,num=m(a*u+b*v),den=m(c*u+d*v);return (den===0?p:m(num*inv(den)))===x;}).length,fs=new Map(G.map(g=>[key(g),F(g)**2]));
const vis=new Set(),C=[];for(const g of G){if(vis.has(key(g)))continue;const c=new Map();for(const x of G){const h=cn(mul(mul(x,g),iv(x)));c.set(key(h),h);}for(const k of c.keys())vis.add(k);C.push({g,c:[...c.values()],order:order(g),F:F(g)});}
const dot=(g,h)=>[h.c.reduce((s,x)=>s+fs.get(key(mul(iv(g.g),x))),0),h.c.length];
let bn=0,bd=0,out=[];for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
const a=dot(C[i],C[i]), b=dot(C[j],C[j]), c=dot(C[i],C[j]), dn=a[0]*b[1]*c[1]+b[0]*a[1]*c[1]-2*c[0]*a[1]*b[1],dd=a[1]*b[1]*c[1];if(!bd||dn*bd<bn*dd){bn=dn;bd=dd;out=[]}if(dn*bd===bn*dd)out.push({classes:[i,j],nums:[a,b,c],orders:[C[i].order,C[j].order]});}
return {p,order:G.length, classes:C.map(({c,order,F})=>[c.length,order,F]),min:[bn,bd],out};
};
for (const p of [3,7,11]) console.log(verify(p));
```
