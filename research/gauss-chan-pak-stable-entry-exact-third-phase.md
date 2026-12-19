# The extra precision bit is exactly one, in both nested cover clocks

Let f(k)=k or k³, let t be the number of wrappers, and let v_t be the largest s such that B^t f is in the stable image of the raw evaluation vector modulo 2^s. The extra bit in [Heraclitus's three-phase law](https://github.com/eliottcassidy2000/math/blob/9cf8f18fefb721d2a5b63c35e61ad309c3dfa60d/research/heraclitus-chan-pak-polynomial-stable-entry-three-clock.md) is exact:

    v_t = 2t + a + [t ≡ 1 (mod 3)],     a=1 for k, 2 for k³.

There is a further difference at the *single* Hamilton read F(1): on the middle phase its nilpotent error gains at least two bits for the singleton, but exactly one for the cubic start.

## A finite coefficient quotient certifies all t

Use the parity-branch operators and G,N,U,J from [Weil's analytic splitting](https://github.com/eliottcassidy2000/math/blob/13094b8fbbd43f5057e088f91e7b071fd9a1b19c/research/weil-chan-pak-half-linear-entry-analytic-polynomial.md). The nilpotent coordinate is x_t=N^t(e−J(o−Ge)) with accompanying odd branch Gx_t. Divide it by 2^(2t+a) and call the result g_t. It then obeys the integral update g_(t+1)=(N/4)g_t.

Work in the 32-dimensional coefficient quotient (Z/32)[x]/(Q^16), Q=x²−x. Translation by either 1 preserves the ideal: Q(x±1)−Q(x) is twice a polynomial, and (Q+2R)^16≡Q^16 mod 32 by the binomial valuations. The same computation shows shifts commute with multiplication by Q^16 modulo 32. Consequently A,C,D,E and the contractions and inverse series defining G,N,U,J descend. Reducing the coefficient matrix for N modulo 16 and dividing by four gives N/4 modulo four on the quotient. This division is valid on discarded multiples of Q^16: commuting the multiplication through N leaves an error divisible by 32, and N itself has coefficientwise four-divisibility. Evaluating the quotient modulo four is valid at every integer because Q is even-valued.

Each normalized starting vector returns exactly to itself after 48 steps modulo four in this quotient. On those 48 rows the even and odd branch values at x=0,1,2,3, as strings modulo four, depend only on t mod 3:

| Start | t mod 3 | g_t(0..3) | (Gg_t)(0..3) |
|---|---:|---|---|
| k | 0 | 0321 | 1313 |
| k | 1 | 0020 | 0220 |
| k | 2 | 0103 | 3311 |
| k³ | 0 | 0123 | 3131 |
| k³ | 1 | 0222 | 2002 |
| k³ | 2 | 0103 | 3311 |

In the middle phase both branches are divisible by two but not identically zero modulo four. Otherwise there is a unit entry. The polynomial functions are periodic mod 4 at those four argument values, so this proves the full-vector claim. The scalar read is the odd branch at x=0, which is 0 mod 4 for the singleton in the middle phase and 2 for the cubic.

## Exact replay

```js
function make(d=16,mod=32){const n=2*d,cut=(x)=>((x%mod)+mod)%mod;
const bin=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
const p=Array(n).fill(0);for(let j=0;j<d;j++)p[d+j]=cut(bin(d,j)*((-1)**(d-j)));
function reduce(a){a=a.map(cut);for(let i=a.length-1;i>=n;i--){let t=a[i];if(t)for(let j=d;j<n;j++)a[i-n+j]=cut(a[i-n+j]-t*p[j]);}a.length=n;return Array.from(a,x=>x??0);}
const I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),zero=()=>I.map(r=>r.map(()=>0));
const lin=fn=>I.map(fn), plus=(M,N,s=1)=>M.map((r,i)=>r.map((x,j)=>cut(x+s*N[i][j]))), app=(M,a)=>Array.from({length:n},(_,j)=>cut(M.reduce((v,m,i)=>v+a[i]*m[j],0))), compose=(M,N)=>N.map(a=>app(M,a));
const shift=(v,s)=>reduce(v.reduce((out,a,i)=>{for(let j=0;j<=i;j++)out[j]+=a*bin(i,j)*s**(i-j);return out},Array(n).fill(0)));
const mul=(v,a)=>reduce(v.reduce((out,c,i)=>{for(let j=0;j<a.length;j++)out[i+j]+=a[j]*c;return out},Array(n+a.length-1).fill(0)));
const diff=(v,s)=>v.map((z,i)=>cUt(z-s[i]));function cUt(a){return cut(a);}
const A=lin(v=>mul(v,[0,0,4])), C=lin(v=>mul(diff(v,shift(v,-1)),[0,2])), D=lin(v=>mul(diff(shift(v,1),v),[1,2])), E=lin(v=>mul(v,[1,4,4]));
const inverse=M=>{const H=plus(I,M,-1);let V=I,P=I;for(let j=1;j<6;j++){P=compose(H,P);V=plus(V,P);}return V;};
const Ei=inverse(E);
let G=zero();for(let i=0;i<6;i++)G=compose(Ei,plus(plus(compose(G,A),compose(compose(G,C),G)),D,-1));
const N=plus(A,compose(C,G)), U=plus(E,compose(G,C),-1),Ui=inverse(U);let J=zero();for(let i=0;i<5;i++)J=compose(plus(compose(N,J),C),Ui);
const M=N.map(r=>r.map(z=>{if(z%4)throw Error("four");return(z/4)%4}));
function init(deg){const e=Array(n).fill(0),o=[...e];e[deg]=2**deg;for(let j=0;j<=deg;j++)o[j]=bin(deg,j)*2**j;
const x=diff(e,app(J,diff(o,app(G,e))));const b=2**(deg===1?1:2);
return x.map(z=>{if(z%b)throw Error("init");return(z/b)%4;});}
return{init,M,app,shift,G,n};}
const r=make();
const val=(f,k)=>f.reduceRight((a,z)=>(k*a+z)%4,0);
const pair=(f,g)=>[f,g].map(v=>Array.from({length:4},(_,k)=>val(v,k)).join("")).join("/");
for(const [d,table] of [[1,["0321/1313","0020/0220","0103/3311"]],[3,["0123/3131","0222/2002","0103/3311"]]]){
 const start=r.init(d);let f=start;
 for(let t=0;t<48;t++){
  if(pair(f,r.app(r.G,f))!==table[t%3])throw Error("phase");
  f=r.app(r.M,f).map(z=>z%4);
 }
 if(f.join()!==start.join())throw Error("period");
}
```
This concerns stable-image entry for the two actual cover polynomials. It does not address arbitrary raw states, for which the shorter general bound fails, or exact Chan–Pak coverage.
