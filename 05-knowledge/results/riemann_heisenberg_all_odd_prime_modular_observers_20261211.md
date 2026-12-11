# The modular Heisenberg observer count at every odd prime

The [characteristic-three tournament calculation](riemann_nim_heisenberg_char_three_sharp_modular_observers_20261211.md) extends to every odd prime p. Protect the regular left action of the exponent-p Heisenberg group H of order p³ on field-word sites in characteristic p. The least number of simultaneous linear observers for freely chosen equivariant dynamics is
`p(p−1)`,
and with exactly this many observers, the shortest possible horizon is p+2. Both are attained by an invertible right multiplication. A site-permutation clock still needs p² observers. This gives an infinite Cayley tournament family: select differences by putting their first nonzero field coordinate in a fixed choice of one from each opposite pair.

## Universal lower bound

Use generators xy=z yx with z central and all group elements of order dividing p. Let A=F_p[H] and w=z−1. The algebra is free of rank p² over F_p[w]/w^p, and A/wA is commutative. Thus taking a commutator adds one w-adic digit, including for nested commutators, since w is central.

For u of augmentation zero, we claim u^p∈w^(p−1)A. Here is a direct noncommutative freshman's dream at the necessary precision. With central t and x=a+tb, the derivative of x^p is Σ x^i b x^(p−1−i)=(ad x)^(p−1)(b), since the signed binomial coefficients at p−1 all equal 1 in F_p. It vanishes modulo w^(p−1). Hence (a+tb)^p has only its constant and degree-p terms modulo that ideal. Put t=1 and iterate over the group basis to get u^p≡Σ u_g^p g^p=0. Its image has dimension at most p², so dim ker(multiplication by u)≥(p³−p²)/p=p(p−1). Removing the augmentation scalar from any right-multiplication update gives just such a u. Its nullspace is an eigenspace of the original update, and temporal readings restricted there are scalar repetitions. This proves the observation lower bound.

## A multiplier with a unit leading coefficient

Take u=x+a y−(1+a) with a∈F_p to be chosen. In the expansion of (x+a y)^p, the coefficient of each mixed ordered word is a^k times a Gaussian binomial [p choose k]_Z, evaluated at z or z^(-1) according to the ordering. The product formula for this polynomial (or the skew-binomial recurrence) implies divisibility by Φ_p(Z): its numerator vanishes at a primitive p-th root while every denominator there is nonzero. Its quotient by Φ_p at Z=1 is binom(p,k)/p. In characteristic p, Φ_p(z)=w^(p−1); the pure terms cancel with (1+a)^p. Hence u^p=w^(p−1)v and
`aug(v)=Σ_(k=1..p−1) [binom(p,k)/p] a^k mod p.`
This is a nonzero polynomial of degree ≤p−1 (the first coefficient is one), so there exists a∈F_p at which it does not vanish, necessarily a≠0. Then v is a unit, by reduction mod the nilpotent ideal (w) to the commutative local group algebra. This avoids assuming a=1 works at every prime.

Mod w, multiplication by u is multiplication by X+aY in F_p[X,Y]/(X^p,Y^p). A linear coordinate change yields multiplication by a single variable. Its t-th power has rank p(p−t) for 0≤t≤p. Because u^p is w^(p−1) times a unit, the actual rank at power p+t is the same p(p−t), and u^(2p)=0. The kernel of multiplication by u lies in wA. Thus in its Smith form over F_p[w]/w^p there are p²−p unit entries (rank mod w) and the remaining p entries are nonzero, since otherwise a primitive vector would lie in the kernel. The F_p-rank is at least p(p²−p)+p, and the universal lower bound on the kernel makes this equality. All p(p−1) Jordan chains have length at least p, since the rank at power p is p². The subsequent ranks show exactly p chains have length 2p and all p(p−2) others have length p.

## Optimal time with that many observers

In each group of chains take one length-2p chain A and p−2 length-p chains B_i. Read A_0 and B_(i,0)+A_(2+i) for 0≤i<p−2. Times 0,…,p+1 on the first observer reveal the first p+2 entries of A; time p on the other observers reveals all remaining entries of A, since each B has already ended. Their earlier mixed reads then recover every B. The update 1+u is invertible and spans the same first p+2 temporal powers as u by a unit triangular binomial change of basis. Each of the p groups uses p−1 observers. Fewer time steps could not recover p³ words since (p+1)p(p−1)<p³. In contrast, equivariant site permutations are right translations, whose nontrivial cycles have length p. This statement is about freely chosen linear dynamics, not the oriented graph's native adjacency update.

## Exact replay

The small-rank checks construct the group-algebra operator directly at p=3,5,7 and test its rank and all the ranks from power p through 2p.

```js
console.log((function(){
function check(p){
 const n=p**3,V=[];for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++)V.push([x,y,z]);
 const e=(x,y,z)=>p*p*x+p*y+z;
 const table=V.map(([x,y,z])=>Uint16Array.from(V,([a,b,c])=>e((x+a)%p,(y+b)%p,(z+c+x*b)%p)));
 const b=i=>Uint8Array.from({length:n},(_,j)=>+(i===j));
 const mult=(a,b)=>{const out=new Uint8Array(n);for(let i=0;i<n;i++)if(a[i])for(let j=0;j<n;j++)if(b[j]){
   const k=table[i][j];out[k]=(out[k]+a[i]*b[j])%p;
 }return out;};
 const mat=x=>table.map(row=>{const a=new Uint8Array(n);for(let j=0;j<n;j++)a[row[j]]=x[j];return a;});
 const rank=A=>{let c=0;for(let j=0;j<n;j++){
  const i=A.findIndex((x,i)=>i>=c&&x[j]);if(i<0)continue;
  [A[i],A[c]]=[A[c],A[i]];let inv=1;while(inv*A[c][j]%p!==1)inv++;
  for(let k=j;k<n;k++)A[c][k]=A[c][k]*inv%p;
  for(let i=c+1;i<n;i++)if(A[i][j]){
   const u=A[i][j];for(let k=j;k<n;k++)A[i][k]=(A[i][k]+p*p-u*A[c][k])%p;
  }
  c++;
 }return c;};
 for(let a=1;a<p;a++){
   let u=b(p*p);u[p]=a;u[0]=(2*p-1-a)%p;
   let U=b(0);for(let t=0;t<p;t++)U=mult(U,u);
   if(V.reduce((s,_,j)=>s+(j%p===0?U[j]:0),0)%p===0)continue;
   const ranks=[rank(mat(u))];
   for(let t=0;t<=p;t++){ranks.push(rank(mat(U)));U=mult(U,u);}
   if(ranks[0]!==n-p*(p-1)||ranks.slice(1).some((v,t)=>v!==p*(p-t)))throw Error([p,a,ranks]);
   return {p,a,ranks};
 }
 throw Error("no unit");
}
return [3,5,7].map(check);
})());
```
