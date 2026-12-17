# Two prime classes never lose a dyadic phase character

Extend the [physical continuation character-sumset law](https://github.com/eliottcassidy2000/math/blob/b444f9ebabc7b8d1e661b4fd1f6646622c9ca845/research/lonely-runner-dyadic-continuation-degree-sumset-law.md). In every odd characteristic p congruent to **3 or 5 mod 8**, pairs already span the full dyadic phase read space at every grid size. This holds for *any* anti-periodic sign vector with all entries ±1, not just the physical quarter-band. For the physical quarter-band, the exact minimum degree over the integers is verified to be **three on every dyadic grid from 64 through 16384** (pairs on 16 and 32). This is finite read-lattice recovery, not an unbounded lonely-time search.

## Why those classes cannot lose an odd mode

Use n=N/4, m=n/2 and F(X)=sum of the first m signs times their corresponding powers. The odd modes are the roots of X^m+1. For n≥8 and an odd prime p≡3 or 5 mod 8, the multiplicative order of p modulo n is n/4 (successive squaring adds one to the 2-adic valuation of p^(2^j)−1 for j≥1). Thus the polynomial X^m+1 has exactly two irreducible factors of degree m/2.

If p≡5 mod 8, write Y=X^(m/2) and split as (Y−i)(Y+i), i²=−1. These have the required degree and are the factors just identified. Each coefficient of the remainder of F is a signed pair ±1±i, which cannot vanish because i is not ±1 in odd characteristic.

If p≡3 mod 8, put Y=X^(m/4). The factors are Y²−aY−1 and Y²+aY−1, with a²=−2 solvable by quadratic reciprocity. Consider either factor, taking its signed choice of a. Each four-coefficient block in powers of Y has coefficients c_0,c_1,c_2,c_3 in {−1,1}; its constant remainder is c_0+c_2+a c_3. For it to vanish requires a=±2, since a and c_3 are nonzero. Then p must divide 6, hence p=3. At p=3, cancellation requires c_0=c_2=a c_3, and the coefficient of Y reduces to c_1≠0. This holds for each residue class of the exponent modulo m/4, so the factors cannot divide F. At n=4 the two elementary cases are the degree-one or irreducible-quadratic versions of the same argument.

Hence every odd mode survives in these characteristics. Two odd modes sum to every even mode, so degree two suffices. The phenomenon is arithmetic, not just preservation of real rank: the 64-grid has an actual degree-two defect mod 17, which lies in a different prime class. Compare [the odd determinant of the binary pivot bank](https://github.com/eliottcassidy2000/math/blob/0295331a78cdacbf1481a920bbc5b74bcb9ccb39/research/lonely-runner-pivot-continuation-tensor-no-dyadic-smith-loss.md) and the [named Frobenius support atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/power-incidence-order-shadow-and-named-cycle-types.md): in this calculation Frobenius orbit size identifies the irreducible blocks, while the integral sign pattern prevents their vanishing. No analytic inference about Frobenius or zeros follows.

## Finite all-modulus extension

For every grid through N=16384 the Euclidean replay finds no gcd loss at any odd prime p≤N/32. The larger odd primes are covered by the existing Hadamard/sumset proof of degree three, and characteristic two by the existing pivot theorem. Thus the integer lattice through degree three is saturated on this whole range. To see that degree two fails at every grid N≥64 listed here, compute the integer pivot determinant modulo 1009 (up to sign): it is the resultant of X^m+1 and F divided by 2^(m−1). The checked residues for N≥64 are never 0 or ±1. So the pivot determinant has an odd prime divisor, without needing to factor the determinant. In that characteristic some odd mode is missing and products of two odd modes cannot recover it. This proves minimality. The congruence-class theorem does not settle all small primes for larger grids, or the existence of a single square read bank with unit determinant.

```js
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(i=>p%i);
const mod=(x,p)=>(x%p+p)%p;
function loss(N,p){const m=N/8;let a=Array(m+1).fill(0);a[0]=a[m]=1;
 let b=[],x=1;for(let i=0;i<m;i++,x=5*x%N)b.push(Math.min(x,N-x)>=N/4?1:p-1);
 const inv=Array(p).fill(0);inv[1]=1;for(let j=2;j<p;j++)inv[j]=p-Math.floor(p/j)*inv[p%j]%p;
 while(b.length){let f=inv[b.at(-1)];for(let i=a.length-1;i>=b.length-1;i--)if(a[i]){let s=a[i]*f%p;for(let j=b.length-1;j>=0;j--)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-s*b[j],p);}
 while(a.length&&a.at(-1)===0)a.pop();[a,b]=[b,a];}return a.length-1;}
for(let N=16;N<=16384;N*=2)for(let p=3;p<=N/32;p+=2)if(prime(p)&&loss(N,p)!==0)throw [N,p];const mod=(x,p)=>(x%p+p)%p;
function normMod(N,p){const m=N/8,inv=Array(p).fill(0);inv[1]=1;for(let j=2;j<p;j++)inv[j]=p-Math.floor(p/j)*inv[p%j]%p;
 function pow(x,k){let r=1;for(;k;k>>=1,x=x*x%p)if(k&1)r=r*x%p;return r;}
 let a=Array(m+1).fill(0);a[0]=a[m]=1;let b=[],x=1;for(let i=0;i<m;i++,x=5*x%N)b.push(Math.min(x,N-x)>=N/4?1:p-1);
 let out=pow(inv[2],m-1);
 while(b.length>1){let da=a.length-1,db=b.length-1,lc=b[db],f=inv[lc];for(let i=da;i>=db;i--)if(a[i]){let s=a[i]*f%p;for(let j=db;j>=0;j--)a[i-db+j]=mod(a[i-db+j]-s*b[j],p);}
 while(a.length&&a.at(-1)===0)a.pop();if(!a.length)return 0;
 out=out*pow(lc,da-a.length+1)%p;if(da*db%2)out=mod(-out,p);[a,b]=[b,a];}
 return out*pow(b[0],a.length-1)%p;
}
const residues=[];for(let N=16;N<=16384;N*=2)residues.push(normMod(N,1009));
if(residues.join()!=="1,1,17,941,751,328,259,723,568,336,894")throw Error("unit witnesses");
```
