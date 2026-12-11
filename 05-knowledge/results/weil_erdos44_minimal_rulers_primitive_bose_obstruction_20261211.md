# The two shortest five-mark Sidon rulers obstruct the primitive Bose route

On [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44), the recent [trace-one](https://github.com/eliottcassidy2000/math/commit/8dd83da8448cb63946b372675a6e0be3a89e07a1), [fixed-clock](https://github.com/eliottcassidy2000/math/commit/634f5968cd92aa699edadb06f1487ea37828a9ef), and [trace-twist](https://github.com/eliottcassidy2000/math/commit/98a132f4cd1dc3887ee7385924c501e8c4428c7d) constructions realize entire families by putting fixed powers of a primitive element on one affine line. Here is a limitation uniform in the characteristic, even if the line, primitive element, and direction are all free:

- A = {0,1,4,9,11} occurs on such a line exactly for q=5.
- B = {0,2,7,8,11} never occurs on such a line.

“Occurs” means that the five marks give distinct exponent residues and their powers lie on one affine F_q-line in F_(q^2). It allows any ordinary translation or reflection. These are exactly the two five-mark Sidon rulers of minimum span, up to reflection (finite enumeration below). This does not obstruct arbitrary Sidon extensions, other finite-field constructions, or repairs that add some prefix marks after constructing a Bose set.

## Two symmetric coordinates suffice

Write X=h, Y=h^q for a primitive h. After translation and reflection as needed, use marks 0,1,4 as anchors. For A this is literal; for B subtract 7 to get {-7,-5,0,1,4}. For any signed integer n, collinearity on the line through 1 and X is equivalent to
```
F_n(X)=F_n(Y),     F_n(z)=(z^n-1)/(z-1).
```
The denominators and X-Y are nonzero for primitive h. Put S=X+Y and P=XY. Write U_j=(X^(j+1)-Y^(j+1))/(X-Y), so U_0=1, U_1=S, U_j=S U_(j-1)-P U_(j-2). The fourth-power mark gives 1+S+S^2-P=0, so use P=1+S+S^2 throughout. An extra positive mark n gives f_n(S)=sum_(j=0)^(n-2) U_j=0. For a negative mark -n, clearing P^n gives g_n(S)=sum_(j=0)^(n-1) P^(n-1-j) U_j=0.

The integer resultants are
```
Res(f_9,f_11)=125,       Res(g_5,g_7)=64.
```
All leading coefficients here are units over every field. The resultants therefore confine A to characteristic 5 and B to characteristic 2. In those exceptional fields, the gcds of their two equations, in monic form, are respectively
```
S^3-2                    over F_5,
S^6+S^5+S^3+S^2+1         over F_2.
```

## The small residual fields

For A, the linear root of S^3-2 in F_5 is 3. The quadratic factor is S^2+3S+4. On a quadratic root, S^2=2S+1 and the discriminant S^2-4P of the equation for X is 3, which is a square in F_25. Hence X lies in F_25, impossible for a primitive h whose trace S is outside F_5: the order bound forces q<=5. At S=3 instead, P=3 and X^2-3X+3=0 is irreducible over F_5. A root X satisfies X^6=3 by its norm. Thus X^12=-1 and X^24=1, while X^8=4X+1 is not 1. It has order 24. Both extra polynomials vanish at S=3, and so this q=5 example genuinely has its five distinct requested powers on the line.

For B, the displayed degree-six polynomial is irreducible over F_2 and divides (S^2+S+1)^21-1 (finite checks below). Thus S can appear in F_q only with q>=64, but its norm P has order dividing 21. The norm of primitive X must have order q-1, a contradiction.

The extra length-one pattern {0,1,3,7,12} gives a tiny hand check of the same phenomenon. Mark 3 forces S=-1, and mark 7 gives 2P(1-P)=0, ruling out a primitive chart in odd characteristic since P=1 then forces X^3=1. In characteristic 2, mark 12 is equivalent to X^13+Y^13=1; using S=1 and the power-sum recurrence its difference from 1 is P(P+1)^5. Again X has order 3 and there cannot be five distinct marks. The span-11 certificate improves on this example.

## Exact replay (Node.js)

```js
const ck=(x)=>{if(!x)throw Error('certificate failed');};
const add=(a,b)=>{const r=Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));while(r.length&&!r.at(-1))r.pop();return r;};
const mul=(a,b)=>b.reduce((r,c,i)=>add(r,[...Array(i).fill(0n),...a.map(x=>c*x)]),[]);
const P=[1n,1n,1n], U=[[1n],[0n,1n]], powers=[[1n]];
for(let j=1;j<=9;j++){
  powers[j]=mul(powers[j-1],P);
  if(j>=2)U[j]=add(mul([0n,1n],U[j-1]),mul([-1n,-1n,-1n],U[j-2]));
}
const f=n=>U.slice(0,n-1).reduce(add,[]);
const g=n=>U.slice(0,n).map((u,j)=>mul(u,powers[n-1-j])).reduce(add,[]);
function res(f,g){
  const m=f.length-1,n=g.length-1;
  const A=Array.from({length:m+n},(_,i)=>Array.from({length:m+n},(_,j)=>i<n?(f[j-i]??0n):(g[j-i+n]??0n)));
  let old=1n,sign=1n;
  for(let k=0;k<A.length-1;k++){
    if(!A[k][k]){
      let i=k+1;while(i<A.length&&!A[i][k])i++;
      if(i===A.length)return 0n;
      [A[i],A[k]]=[A[k],A[i]];sign=-sign;
    }
    for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
      const z=A[i][j]*A[k][k]-A[i][k]*A[k][j];
      ck(z%old===0n);A[i][j]=z/old;
    }
    old=A[k][k];for(let i=k+1;i<A.length;i++)A[i][k]=0n;
  }
  return sign*A.at(-1).at(-1);
}
const mod=(x,p)=>(x%p+p)%p;
const norm=(a,p)=>{const b=a.map(x=>mod(x,p));while(b.length&&!b.at(-1))b.pop();return b;};
const inv=(x,p)=>{for(let j=1n;j<p;j++)if(j*x%p===1n)return j;throw Error();};
function rem(a,b,p){
  a=norm(a,p);
  while(a.length>=b.length){
    const d=a.length-b.length,c=mod(a.at(-1)*inv(b.at(-1),p),p);
    for(let j=0;j<b.length;j++)a[j+d]=mod(a[j+d]-c*b[j],p);
    while(a.length&&!a.at(-1))a.pop();
  }
  return a;
}
function gcd(a,b,p){
  a=norm(a,p);b=norm(b,p);
  while(b.length)[a,b]=[b,rem(a,b,p)];
  return a.map(x=>mod(x*inv(a.at(-1),p),p));
}
const D=[1n,0n,1n,1n,0n,1n,1n], Z=[0n,1n];
ck(res(f(9),f(11))===125n && res(g(5),g(7))===64n);
ck(gcd(f(9),f(11),5n).join()==='3,0,0,1');
ck(gcd(g(5),g(7),2n).join()===D.join());
let w=Z;
for(let k=1;k<=6;k++){
  w=rem(mul(w,w),D,2n);
  ck(gcd(D,add(w,Z),2n).join()===(k<6?'1':D.join()));
}
let r=[1n];for(let j=0;j<21;j++)r=rem(mul(r,P),D,2n);ck(r.join()==='1');
const rulers=[];
for(let n=4;n<=11;n++)for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const A=[0,a,b,c,n],d=[];
  for(let j=0;j<5;j++)for(let i=0;i<j;i++)d.push(A[j]-A[i]);
  if(new Set(d).size===10)rulers.push(A.join());
}
ck(rulers.join(';')==='0,1,4,9,11;0,2,7,8,11;0,2,7,10,11;0,3,4,9,11');
```

Archive parallels: [Jordan–Dedekind exact divisor tests](https://github.com/eliottcassidy2000/math/commit/3f6d35ef504b1426bc6ae7fc900bd9c84d06c980) suggest narrowing the norm by its divisor order; [the reverse-Markov gap integral](https://github.com/eliottcassidy2000/math/commit/35bc6f1d4d0658ddde52238ba8c47aae9a9c6490) suggests separating the finite exceptional parameters from the generic regime; [equivariant odd-group carriers](https://github.com/eliottcassidy2000/math/commit/cd6f29853943f10843322021a45e2d00d3b0bfd8) suggest using the unordered conjugate pair rather than making an arbitrary choice of a conjugate.
