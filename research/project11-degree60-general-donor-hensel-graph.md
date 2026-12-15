# The shared degree-five donor has a four-parameter Hensel graph

Use the [marked degree-60 Witt repair](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b9a96ef2512e691c073491cd631c01cb9c23d64/notes/project11-degree60-witt-line-shared-axis-hensel.md), keeping its three phases, first arm Xv+Z with normalized constant coefficient of v equal to one, and its exact normalized chord ratio. Instead of Y+5tY³, allow the entire donor chart
```
Y_u = Y + 5 ∑_(i=0..4) u_i Y^i,     u_i ∈ Z5.
```
For the same determinant D, its divided first digit is **D/25 ≡ −u₃ + 2u₄² mod 5** coefficientwise. Consequently for every choice of u₀,u₁,u₂,u₄ there is exactly one u₃ with the marked line, satisfying u₃≡2u₄² mod 5. For that donor there is exactly one normalized v. This describes the fiber in this parametrized chart, not the quotient by donor translations or scaling.

**Proof and replay.** The denominator of the ratio has unit residue 1; its inverse expands by a geometric series in a term divisible by 5. Modulo 125 every product is a polynomial of total degree at most two in the five u_i (each variable carries a factor of 5). Evaluate at every binary-digit-sized residue coordinate in F5 (3125 evaluations in the standalone replay below). For each coordinate the degree is less than five, so vanishing on this product grid implies coefficientwise vanishing over Z/125 as well: perform interpolation on 0,1,2 in each coordinate, with unit Vandermonde determinants. Thus the displayed formula holds coefficientwise, including divisibility by 25. At any fixed four free parameters the derivative of D/25 in u₃ is −1 mod 5, so Hensel gives the unique solution. The same nonzero unit minor as in the one-parameter case reconstructs v; rank four mod 5 is uniform because the ratio retains its residue. All named residues and the period 60 consequently remain unchanged. The free donor coordinates buy a family of compatible local lifts, not an integral pivot controlled across primes.

As with the [Gilbreath marked carry](https://github.com/eliottcassidy2000/math/blob/eac4ff3a184f69dc00ea6564afed3c8833184a9b/research/gilbreath-389-seam-single-carry-and-four-prime-histories.md), retaining only first-order reports misses a genuine quadratic response. Here it is in u₄ and the correcting coordinate is u₃; no claim is made about the infinite prime wall.

~~~js
const mod=(x,m)=>((x%m)+m)%m, V=(...v)=>Array.from({length:5},(_,i)=>v[i]||0), add=(x,y,m=25)=>x.map((v,i)=>mod(v+y[i],m)), mul=(x,y,m=25)=>{
 const a=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)a[i+j]+=x[i]*y[j];for(let i=8;i>=5;i--){a[i-5]+=a[i];a[i-4]+=a[i];}return a.slice(0,5).map(x=>mod(x,m));
}, scale=(a,c,m=25)=>a.map(x=>mod(c*x,m)),
 ev=(a,x,m=25)=>a.slice().reverse().reduce((b,c)=>add(mul(b,x,m),V(c),m),V()),
 eq=(a,b)=>a.every((x,i)=>x===b[i]),
 tr=a=>{let s=V();for(let j=0;j<5;j++)s=add(s,ev(a,V(j,1),5),5);return s;};


function evalK(k,j=0,t0=0){
const M=5**k,Y=V(0,1);if(Array.isArray(t0)){for(let i=0;i<5;i++)Y[i]+=5*t0[i];}else Y[j]+=5*t0;
let w=2;for(let d=5;d<M;d*=5){for(let h=0;h<5;h++)if(((w+h*d)**2+1)%(5*d)===0){w+=h*d;break;}}
let S=V(1,1);for(let i=1;i<k;i++){let a=V(1);for(let j=0;j<5;j++)a=mul(a,S,M);a=add(a,scale(add(S,V(1),M),-1,M),M);S=add(S,a,M);}
const S2=ev(S,S,M),D=add(ev(Y,S,M),scale(Y,-1,M),M),t=add(V(1),scale(D,-1,M),M);let inv=V(1),c=V(1);for(let i=1;i<k;i++){c=mul(c,t,M);inv=add(inv,c,M);}
const r=mul(add(ev(Y,S2,M),scale(Y,-1,M),M),inv,M);
const A=Array.from({length:5},(_,i)=>{let v=V();v[i]=1;return add(add(scale(ev(v,S2,M),-w,M),scale(mul(r,ev(v,S,M),M),-w,M),M),mul(add(r,V(-1),M),v,M),M);});
function det(mask=0){if(mask===31)return 1n;let d=0n,j=0;const row=mask.toString(2).replace(/0/g,'').length;for(let i=0;i<5;i++)if(!(mask>>i&1)){d+=BigInt(A[i][row]*(j++%2?-1:1))*det(mask|(1<<i));}return d;}
return {k,w,A,det:Number((det()%BigInt(M)+BigInt(M))%BigInt(M))};
}



for(let v=0;v<3125;v++){let u=Array.from({length:5},(_,i)=>Math.floor(v/5**i)%5);let a=evalK(3,0,u).det;if(a!==mod(25*(-u[3]+2*u[4]*u[4]),125))throw Error([a,u]);}
console.log("3125");
~~~
