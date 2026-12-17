# The first finite-prime correction in the fixed Witt gate

This follows the [exact polynomial tail](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a082312e6fd6b499e675de6b297087d7965c07f3/sources/effective-ridout-all-depth-eventual-prime-polynomial-and-exact-gate.md) and [all-depth midpoint reflection](https://github.com/eliottcassidy2000/absolute-shtuka/blob/935d5126b022c3bfeaaeb9af26b976ed270c2808/sources/effective-ridout-midpoint-prime-infinity-all-depths.md). Here the degree and cutoff are fixed, and the base tends to infinity. This is a local count, not geometric descent.

Take weights 1,p,…,p^r, r≥3, in each of two slots; total degree ep^r. Write C_b for the count with first weight strictly below bp^r, except C_e includes the endpoint t=ep^r. Set m=r−1, D=r² and
```
F(v)=Σ_(q≥0) (v−q)_+^m/m!
I_b=∫_0^b F(u)F(e−u)du
J_b=∫_0^b [F′(u)F(e−u)+F(u)F′(e−u)]du.
```
Then the first two coefficients, for every fixed integer e≥b≥1, are
```
p^(−D) C_b = I_b + J_b/(2p) + O_(r,e)(p^(−2)).
```
In particular the right derivative at z=0 of A_(1/z)/R_(1/z) has exact sign equal to that of J_e I_ν − I_e J_ν. This gives the finite-prime approach direction by one-dimensional rational quadratures, without first interpolating the full count polynomial. It does not assert the sign is strict for every strict cutoff. An extra coefficient is necessary if the expression vanishes.

## Why only one mesh contributes

Write v=t/p^r and fix the highest-weight coordinate q, a **discrete** index. The weight-one coordinate is forced. After normalizing by the grid cell volume, the m remaining coordinates have mesh p^(−1),…,p^(−m). Fix the coarsest coordinate at a/p. The other m−1 coordinates form a simplex with cap s=v−q−a/p. Their normalized count differs from s_+^(m−1)/(m−1)! by O_(r,e)(p^(−2)): enlarge the simplex by the sum of their mesh widths, at most 2/p². This bound includes the boundary s=0 and is uniform. If s<0 the original count is zero. Weighted summation over a/p costs O_(r,e)(p^(−2)) in total.

The remaining one-dimensional left sum for g(x)=(v−q−x)_+^(m−1)/(m−1)! has integral (v−q)_+^m/m! plus g(0)/(2p) and error O_(r,e)(p^(−2)). For example, use the trapezoid estimate for a function whose first derivative has uniformly bounded total variation; for m=2 it is piecewise linear with one corner. Thus for the slot count W(t),
```
p^(−r(r−1)/2)W(t) = F(v)+F′(v)/(2p)+O_(r,e)(p^(−2)).
```
Multiply the two slot expansions and sum on the mesh 1/p^r; its error is O_(r,e)(p^(−r)) for these Lipschitz integrands. Adding the one possible exact endpoint has no effect at order 1/p. This proves the formula. Integrating F′(u)F(e−u) by parts also gives J_b = 2∫_0^b F(u)F′(e−u)du + F(b)F(e−b).

## Exact sign carrier at the midpoint

For e=2ν, reflection says A_p=2R_p+W(νp^r)^2, giving the following two signed terms, not just the order of the deficit:
```
A_p/R_p − 2 =
p^(−r) [F(ν)^2/I_ν
 + (F(ν)F′(ν)/I_ν − F(ν)^2 J_ν/(2I_ν²))/p
 + O_(r,ν)(p^(−2))].
```
All displayed constants are rational. The small difference must be read on the fixed slice before replacing the two bulk counts by their common limit.

## Exact replay

The digit DP independently counts both slots; interpolation is justified by the affine-chamber proof in the linked polynomial-tail note. The quadratures below use monomial antiderivatives on each unit band and compare **integer** cross-products with both highest coefficients. The 40 checks use r=3,…,6 and five cutoff pairs (two coefficients per count).

```js

function count(p,r,e,v) {
 let S=new Map([["0,0,0",1n]]);
 for(let m=1;m<=r;m++){
  let w=[1n];
  for(let j=0;j<m;j++){
   const z=Array(w.length+p-1).fill(0n);
   for(let a=0;a<w.length;a++)for(let b=0;b<p;b++)z[a+b]+=w[a];
   w=z;
  }
  let next=new Map();
  for(const [key,mul] of S){
   const [c,d,h]=key.split(",").map(Number);
   for(let a=0;a<w.length;a++){
    const b0=(p-(a+c+d+h)%p)%p;
    for(let b=b0;b<w.length;b+=p){
     const u=Math.floor((a+c)/p),v=Math.floor((b+d)/p);
     const g=((a+c)%p+(b+d)%p+h)/p;
     const label=[u,v,g].join(",");
     next.set(label,(next.get(label)||0n)+mul*w[a]*w[b]);
    }
   }
  }
  S=next;
 }
 let A=0n,R=0n;
 for(const [key,w] of S){
  const [c,d,h]=key.split(",").map(Number),N=e-c-d-h;
  if(N>=0){for(let x=0;x<=N;x++){
   const ch=t=>{let b=1n;for(let j=1;j<=r;j++)b=b*BigInt(t+j)/BigInt(j);return b;};
   const f=w*ch(x)*ch(N-x);A+=f;if(c+x<v)R+=f;
  }}
 }
 return [A,R];
}
function direct(p,r,e,v){
 const W=Array(e*p**r+1).fill(0n);W[0]=1n;
 for(let j=0;j<=r;j++){let g=p**j;for(let t=g;t<W.length;t++)W[t]+=W[t-g];}
 let a=0n,b=0n;for(let t=0;t<W.length;t++){let n=W[t]*W[W.length-1-t];a+=n;if(t<v*p**r)b+=n;}
 return [a,b];
}
function differences(samples){
 const q=samples.slice(),out=[];
 while(q.length){out.push(q[0]);for(let i=0;i+1<q.length;i++)q[i]=q[i+1]-q[i];q.pop();}
 return out;
}
function val(coef,x){
 let sum=0n,b=1n;
 for(let k=0;k<coef.length;k++){sum+=coef[k]*b;b=b*BigInt(x-k)/BigInt(k+1);}
 return sum;
}
function polynomial(r,e,v){
 const B=2*r+3,D=r*r;
 const s=Array.from({length:D+2},(_,i)=>count(B+i,r,e,v));
 return s[0].map((_,j)=>{
  const c=differences(s.map(t=>t[j]));
  if(c.pop()!==0n)throw Error("degree");
  return c;
 });
}


function checkCoefficient(r,e,v){
 const m=r-1,D=r*r,B=2*r+3,Z=BigInt;
 function fact(n){let a=1n;for(let j=1;j<=n;j++)a*=Z(j);return a}
 const bin=(n,k)=>fact(n)/(fact(k)*fact(n-k));
 const L=fact(2*m+1),F=fact(m)**2n;
 function slots(top,a,sign,mm){const s=Array(mm+1).fill(0n);
  for(let j=0;j<=top;j++)for(let k=0;k<=mm;k++)s[k]+=bin(mm,k)*Z(a-j)**Z(mm-k)*Z(sign)**Z(k);
  return s;
 }
 const integ=(f,g)=>f.reduce((z,a,i)=>z+g.reduce((w,b,j)=>w+a*b*(L/Z(i+j+1)),0n),0n);
 let I=0n,J=0n;
 const P=polynomial(r,e,v);
 for(let q=0;q<e;q++){
  const f=slots(q,q,1,m),g=slots(e-q-1,e-q,-1,m),
        df=slots(q,q,1,m-1),dg=slots(e-q-1,e-q,-1,m-1);
  I+=integ(f,g); J+=Z(m)*(integ(df,g)+integ(f,dg));
  if(q===v-1||q===e-1){
   const c=P[q===e-1?0:1];
   if(c[D]*L*F!==fact(D)*I)throw Error('leading');
   if((Z(2*D)*c[D-1]-Z(D*(2*B+D-1))*c[D])*L*F!==fact(D)*J)throw Error('next');
  }
 }
}

for(let r=3;r<=6;r++)for(const [e,v] of [[2,1],[3,1],[5,2],[7,3],[11,4]])checkCoefficient(r,e,v);
```
