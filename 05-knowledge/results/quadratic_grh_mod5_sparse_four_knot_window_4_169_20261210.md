# One four-term mod-five GRH sign with prime window below 4.169X

[Gauss's unequal dilation gate](https://github.com/eliottcassidy2000/math/commit/b8a9cc1993d9c1a38db72d0eb4cf7f9add781676) uses each factor to erase one monomial. Here we instead erase all three monomials by one **four-point divided difference** on a sparse lattice, then explicitly locate the additional filter zeros outside the detection strip. The resulting single inequality is equivalent to GRH for the real primitive character χ modulo 5. The inequality remains open unconditionally.

Take b=(104562/100000)² and (t_0,t_1,t_2,t_3)=(1,b¹¹,b¹⁵,b¹⁶). Define w_i=[∏_(j≠i)(t_i−t_j)]⁻¹, c_i=w_i/w_0, and F(X)=Σ_(p>X)χ(p)p⁻²(1−X/p)². The one sign test is
$$
\sum_{i=0}^3 c_i F(t_i X)\le 0
$$
for every sufficiently large integer X. All inputs are rational. Only primes between X and b¹⁶X<4.169X contribute (the endpoint terms vanish). The four-point stencil is sparse, with exponent indices 0, 11, 15, 16 rather than consecutive indices.

## Exact tail, no hidden strip zero

The Lagrange interpolation identity Σ_i w_i t_i^j=0 for j=0,1,2 kills the whole tail. The Mellin multiplier is B(s,3)N(b⁻ˢ), N(z)=Σ_i c_i z^(0,11,15,16)_i. The identity factors N(z)=(1−z)(1−z/b)(1−z/b²)Q(z); the known roots are outside the detection annulus b^(-3/2)<|z|<b⁻¹. For the degree-13 residue Q, the exact certificate below proves **all** its zeros satisfy |z|<b^(-3/2). These extra zeros are allowed: they lie to the right of the detection strip in the s-plane and cannot erase any off-line L-zero in the converse. Positivity at s=3/2 is also checked (alternatively use the sign of the third divided difference of t↦t^(-3/2) and w_0<0).

For the disk test let A(z)=Q(b^(-3/2)z), rescaled to integer coefficients. For a real degree-n polynomial A with constant a and leading coefficient d, a strict Schur step requires |a|<|d| and sends A to [dA(z)−a z^n A(1/z)]/z. If the reduced polynomial has every root inside the disk, then A has no unit-circle root (one would also be a root of the reduction). On the circle the reciprocal has the same modulus, so Rouché applied to the numerator gives all n roots of A inside. All thirteen strict steps pass, with exact gcd reductions.

## Normalized critical-line budget

Use the first 24 certified positive zero brackets and the inverse-cubic tail bound <0.0003 beyond 55 from [the eightfold criterion](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69). For v_i=c_i t_i^(-3/2), the oscillatory numerator has squared modulus Σ_i v_i²+2Σ_(i<j) v_i v_j cos(γ log(t_j/t_i)). The certificate keeps the sign of each cross coefficient, encloses each cosine outwards, and includes both ordinate signs. The first 24 paired contributions total ≤0.4613520300; the tail is ≤0.0376264966 from (105/8)·0.0003·Σ|v_i|/(Σv_i). Total ≤0.4989785266 <0.5. Together with the unchanged no-real-zero argument, the compact integer-to-real step, and the strip nonvanishing check above, this gives both implications in the earlier prime-sign proof. It gives no bound on the onset of the eventual sign.

## Exact replay

All Schur checks and sums are integer or reduced rational operations. The log uses the atanh series; the degree-300 cosine polynomial and Taylor remainder plus Lipschitz enclosure cover the entire input interval. The ordinates are the enlarged width-10⁻⁶ conductor-five brackets, not exact decimal zeros.

```js
const S=10n**20n,U=10n**10n,D=10n**6n,P=104562n,Q=100000n;
const G=[6648453,9831444,11958845,16033821,17566994,19540732,22227405,24588466,26776095,28461035,29707909,33000456,34728812,35868638,38129184,39560572,41842438,44031290,45427300,46492727,48345661,51087751,52125902,53830445].map(BigInt);
const J=[0n,11n,15n,16n],abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
const f=(a,b=1n)=>{let d=gcd(a,b);if(b<0n)d=-d;return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d), neg=([a,b])=>[-a,b],
 mul=([a,b],[c,d])=>f(a*c,b*d), div=([a,b],[c,d])=>f(a*d,b*c),
 sub=(a,b)=>add(a,neg(b)), prod=a=>a.reduce(mul,f(1n));
const up=(n,d)=>(n+d-1n)/d, check=(v,m)=>{if(!v)throw Error(m);};
const B=j=>f(P**(2n*j),Q**(2n*j)), nodes=J.map(B);
const W=nodes.map((a,i)=>div(f(1n),prod(nodes.filter((_,j)=>i!==j).map(b=>sub(a,b)))));
const coeff=W.map(w=>div(w,W[0]));
function integer(a){
 const d=a.reduce((v,[,w])=>v/gcd(v,w)*w,1n), b=a.map(([t,w])=>t*(d/w));const g=b.reduce(gcd,0n);return b.map(x=>x/g);
}
let A=Array.from({length:17},()=>f(0n));J.forEach((j,i)=>A[Number(j)]=coeff[i]);
for(let j=0n;j<=2n;j++){
 const k=A[0], r=div(f(1n),B(j)), next=[k];
 for(let i=1;i<A.length-1;i++)next.push(add(A[i],mul(r,next[i-1])));
 check(add(A.at(-1),mul(r,next.at(-1)))[0]===0n,'moment root'); A=next;
}
let sch=integer(A.map((a,i)=>mul(a,f(Q**(3n*BigInt(i)),P**(3n*BigInt(i))))));let steps=0;
while(sch.length>1){
 const n=sch.length-1,a=sch[0], b=sch[n];check(abs(a)<abs(b),'Schur');
 let z=sch.slice(1).map((u,j)=>b*u-a*sch[n-j-1]);const g=z.reduce(gcd,0n); sch=z.map(x=>x/g);steps++;
}
const v=integer(J.map((j,i)=>mul(coeff[i],f(Q**(3n*j),P**(3n*j))))),
 norm=abs(v.reduce((a,b)=>a+b)), mass=v.map(abs).reduce((a,b)=>a+b);
check(v.reduce((a,b)=>a+b)>0n,'normalization sign');
const u=P-Q,w=P+Q;
let H=0n;
for(let j=1n;j<=47n;j+=2n)H+=4n*S*u**j/(j*w**j);
const Hmax=H+24n+up(4n*S*u**49n,49n*w**47n*(w*w-u*u));
function cos(x){
 let n=S,d=1n,c=S;
 for(let j=1n;j<=150n;j++){
  n*=x*x;d*=S*S*(2n*j-1n)*(2n*j);
  c+=(j%2n?-1n:1n)*(n/d);
 }
 return [c,151n+up(n*x*x,d*S*S*301n*302n)];
}
let budget=0n;
for(const g of G){
 let best=v.reduce((s,t)=>s+t*t,0n)*S;
 for(let k=0;k<4;k++)for(let l=k+1;l<4;l++){
   const e=J[l]-J[k],x=e*H*g/D,y=up(e*Hmax*(g+1n),D),[c,r]=cos(x),
    m=2n*v[k]*v[l], error=r+y-x;
   best+=m*c+abs(m)*error;
 }
 const a=4n*105n**2n*D**6n*U**2n*best,
 d=S*norm**2n*[3n,5n,7n].reduce((t,k)=>t*(4n*g*g+k*k*D*D),1n);
 let l=0n,h=2n*U;while(h-l>1n){let m=(h+l)/2n;if(m*m*d>=a)h=m;else l=m;}
 check(h*h*d>=a,'square root');budget+=h;
}
const tail=up(U*315n*mass,80000n*norm), total=budget+tail;
check(total*1000n<499n*U,'total budget');check(P**32n*1000n<4169n*Q**32n,'span');
console.log({steps, finite:budget.toString(), tail:tail.toString(), bits:total.toString()});
```

## Archive prompts

- [Collatz coalescence sieve](https://github.com/eliottcassidy2000/math/commit/efebf786f3d49f76d40437cd00ad99c04ed07203): use a second certificate to exclude a bad continuation rather than demanding the initial compression preserve everything. The Schur pass checks what the four-point compression adds.
- [The 8 / 15–16–17 archive hinge](https://github.com/eliottcassidy2000/math/commit/ffe6c429ad5b8a3b07cf8f180bb0463e7ae7a33b): use an actual annihilating map rather than assuming a four-node design must come from three common steps.
- [Nine repairs and fifteen recurrent states](https://github.com/eliottcassidy2000/math/commit/34e49c1e921f8a4fa762f83a68c0fd633dddd0e5): keep the full signed cross-coefficient ledger on the four-node support; a triangle bound on all low ordinates would lose the savings.
