# Consecutive cubic translates repair the full pair bank through grid 32768

The [full pair-bank computation](https://github.com/eliottcassidy2000/math/blob/860b65c2936249ef1f35962f7d26f5f9033c26f0/research/lonely-runner-dyadic-pair-cokernel-and-escaping-primes.md) identifies the missing module as the odd part at odd primes. The [cubic theorem](https://github.com/eliottcassidy2000/math/blob/eb9e80bedfd451296088ce2ffe3105d99b1feb2f/research/lonely-runner-dyadic-cubic-continuation-all-scales.md) allows all cubic patterns. On the dyadic grids 64 through 32768, one pattern suffices: three consecutive shifts, with all their cyclic translates, added to the full pair bank.

Let n=N/4, m=n/2, and f(i) be the quarter-band signs on 5^i modulo N. Write H(X) for the length-m polynomial of the antiperiodic signs h(i)=f(i)f(i+1)f(i+2). At odd primes the physical product of three Boolean indicators supplies h after subtracting lower-degree observations and inverting 2. Its translates add the ideal (H) on the odd summand of the phase lattice. Thus the sharp test at an odd prime is whether F and H share a root of X^m+1, not whether their norms share a prime. At 2 the full pair bank already suffices.

On N=128 through 32768 the odd norm parts are coprime. **The first obstructed grid, N=64, is more informative:** both odd norms are 17, but F vanishes only at z=11 and H only at z=5 among the eight roots of X^8+1 mod 17. So the cubic repairs the precise missing mode despite both orbit matrices having the same Smith prime. The 0,1,3 pattern also repairs every tested grid, with coprime odd norms even at N=64. This is finite evidence, not an all-height claim or a Lonely Runner proof.

## Exact replay

The norm recurses by eliminating odd powers, A(X²)+XB(X²) -> A(Y)^2−YB(Y)^2, reduced modulo Y^(m/2)+1. This is an exact integer computation, not evaluation at floating-point roots.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const norm=(a)=>{if(a.length===1)return a[0];const m=a.length/2,b=Array(m).fill(0n);
for(let i=0;i<m;i++)for(let j=0;j<m;j++){
let r=i+j,t=r>=m,k=r%m;b[k]+=(t?-1n:1n)*a[2*i]*a[2*j];r++;t=r>=m;k=r%m;b[k]-=(t?-1n:1n)*a[2*i+1]*a[2*j+1];}
return norm(b);};

for(let N=16;N<=32768;N*=2){
 let n=N/4,m=n/2,x=1,f=[];
 for(let i=0;i<n;i++,x=x*5%N) f.push(BigInt(Math.min(x,N-x)>N/4?1:-1));
 const scale=1n<<BigInt(m-1),F=f.slice(0,m),D=norm(F)/scale;
 for(const c of [2,3]){
   const H=F.map((a,i)=>a*f[(i+1)%n]*f[(i+c)%n]), E=norm(H)/scale;
   if(gcd(D,E)!==(N===64&&c===2?17n:1n))throw Error("gcd");
   if(N===64&&c===2){
     const val=(A,z)=>A.reduceRight((y,a)=>(y*z+a)%17n,0n);
     const roots=A=>Array.from({length:16},(_,i)=>BigInt(i+1)).filter(z=>z**8n%17n===16n&&val(A,z)===0n).join();
     if(D!==17n||E!==17n||roots(F)!=="11"||roots(H)!=="5")throw Error("marked roots");
   }
 }
}
```

Archive transfer: the [clock versus cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the return mark; the [one-shared-row oversampling proof](https://github.com/eliottcassidy2000/math/blob/489eeef25aa702b42b1b53fb07feeb4e343ad2c9/research/lonely-runner-primitive-bank-linear-oversampling.md) tracks indices of physical selections. Here those indices alone are insufficient: one must mark which arithmetic direction carries the loss. An all-depth claim now amounts to excluding *simultaneous* zeros of two specified polynomials, which is stronger evidence than merely checking ranks separately by prime.
