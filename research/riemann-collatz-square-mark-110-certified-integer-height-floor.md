# Exponent 110: any integer mark pair with the cycle pins starts above \(2^{4194302}\)

[Hadamard](https://github.com/eliottcassidy2000/math/blob/271f6e214608d0b219ef00d676bc4df6a377d7c4/research/collatz-cheap-square-mark-110-passes-every-finite-modulus.md) and [Nemenyi](https://github.com/eliottcassidy2000/math/blob/046bf208aac0074b8cd6f2248b8f6c9774fc73f4/research/collatz-cheap-square-gap-exponent-110-all-modulus-receipt.md) showed that the word \((2,1,2,3,110)\) passes every finite modulus with both roots pinned to multiples of six. The next integer test has an exact, very large height floor: **any actual start with those two pins has at least 1,262,611 decimal digits**. We have not proved an integer solution exists, proved an obstruction at every height, or ruled out this word on a cycle.

## The four continued fractions

Use Nemenyi's marked reduction
\[
 X^2-dY^2=N,\qquad d=(2^{110}+3)/7,\qquad N=(47\cdot2^{110}+253)/63,
 \qquad X=2^{58}w,\quad Y=9v .
\]
The original first square sum is \((7x+1)/4=(6v)^2\), so \(x=(16Y^2-9)/63\). For a necessary height bound we initially drop the two divisibility pins on \(X,Y\), but still use this exact coordinate conversion for an original start. \(N\) is the product of distinct primes \(715778777531\) and \(1352938370375238919577\); the replay proves primality by full certificates from the factorization of each prime minus one. Thus every norm-\(N\) point has coprime coordinates, both nonzero, and \(Y\) invertible modulo \(N\).

Take \(X,Y>0\). Using [the exponent-38 integral test](https://github.com/eliottcassidy2000/abstract-structures/blob/81aafeb8a0fa6ea8d661f7e38fea59fb02e10286/abstract-concepts/collatz-first-local-survivor-pell-cycle-veto.md), let \(r=XY^{-1}\bmod N\) be one of the four roots of \(d\) mod \(N\), and \(z=(rY-X)/N\). Then \(z/Y\) is reduced and
\[
 \left|\frac zY-\frac{r-\sqrt d}{N}\right|
 =\frac{1}{Y^2(X/Y+\sqrt d)}<\frac{1}{2Y^2}.
\]
It is therefore a convergent. With complete quotients written \((P_i+\sqrt d)/Q_i\), start at \(P_0=-r,Q_0=-N\). The convergent identity from the same proof gives the exact norm-hit test \(Q_{i+1}=(-1)^i\) at zero-based index \(i\).

The integer scan checks the first \(2^{22}\) convergents of **each** root. There are no hits, even before imposing either remaining pin. Root receipts are
\[
116087327805034338618766548875574,\quad
132260015457299094643484869563620,\quad
852317245016937480988111734748813,\quad
836144557364672724963393414060767 .
\]
At the first unexamined index the convergent denominator is at least \(2^{2^{21}}\), by the recurrence \(q_i\ge q_{i-1}+q_{i-2}\), which implies \(q_i\ge2^{\lfloor i/2\rfloor}\). The same is true for every later denominator. The conversion to the original start gives \(x>2^{4194302}>10^{1262610}\). The decimal comparison is also directed and exact in the replay.

The analogy with the [1440 false-pass archive](https://github.com/eliottcassidy2000/abstract-structures/blob/a757ef43a5d4ff16d3ff4150f5e7352b83a71a9a/abstract-concepts/collatz-square-mark-1440-false-pass-and-31-move-surcharge.md) is now more precise: an all-modulus pass says nothing about the height of the *first integral point*. This bound checks a finite initial segment of each continued fraction, not its full period. For the actual cycle question the next useful advance is to find a norm representative by a faster reduction and compute its allowed unit phases, rather than add primes to the sieve or interpret this large height as an obstruction.

## Exact replay

```js
const T=2n**110n,d=(T+3n)/7n,K=(47n*T+253n)/63n,p=715778777531n,q=1352938370375238919577n;
const md=(x,m)=>(x%m+m)%m;
function gcd(a,b){for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,n,m){let x=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)x=x*a%m;return x;}

function trial(a){
 for(let b=2n;b*b<=a;b++)if(a%b===0n)throw Error("composite trial factor");
}
for(const [n,factors] of [[p,[2n,5n,263n,272159231n]],[q,[2n,2n,2n,47n,25243n,16111n,8847624937n]]]){
 if(factors.reduce((x,y)=>x*y,1n)!==n-1n)throw Error("factorization");
 for(const f of new Set(factors)){
  trial(f);let ok=false;
  for(let a=2n;a<=100n;a++)if(pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/f,n)-1n,n)===1n){ok=true;break;}
  if(!ok)throw Error("primality witness");
 }
}
if(p*q!==K||p===q)throw Error("norm not squarefree");
function lg(a,b){
 const S=10n**30n,J=160n,c=a-b,e=a+b;let f=0n;
 for(let i=0n;i<J;i++){const k=2n*i+1n;f+=2n*S*c**k/(k*e**k);}
 const k=2n*J+1n,num=2n*S*c**k,den=k*e**(k-2n)*(e*e-c*c);
 return [f,f+J+(num+den-1n)/den];
}
if(4194302n*lg(2n,1n)[0]<=1262610n*(3n*lg(2n,1n)[1]+lg(5n,4n)[1]))throw Error("decimal bound");
function sqrt(a,p){
 a=md(a,p);if(!a)return 0n;if(pow(a,(p-1n)/2n,p)!==1n)throw Error("nonresidue");
 let v=p-1n,m=0;while(!(v&1n)){v>>=1n;m++;}
 let z=2n;while(pow(z,(p-1n)/2n,p)===1n)z++;
 let c=pow(z,v,p),t=pow(a,v,p),r=pow(a,(v+1n)/2n,p);
 while(t!==1n){let i=1,k=t*t%p;while(k!==1n){k=k*k%p;i++;}let b=pow(c,1n<<BigInt(m-i-1),p);r=r*b%p;c=b*b%p;t=t*c%p;m=i;}
 if((r*r-a)%p)throw Error("root");return r;
}
const rp=sqrt(d,p),rq=sqrt(d,q);
const r0=md(rp+p*md((rq-rp)*pow(p,q-2n,q),q),K);
const r1=md(rp+p*md((-rq-rp)*pow(p,q-2n,q),q),K);
const R=[r0,r1,K-r0,K-r1], L=2**22;
function isqrt(n){let x=2n**BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const s=isqrt(d);
function floor(a,b){let q=a/b;if(a%b&&((a<0n)!==(b<0n)))q--;return q;}
for(const r of R){
 let P=-r,Q=-K,i=0,hits=[];
 for(;i<L;i++){const a=floor(P+s+(Q<0n?1n:0n),Q);let PP=a*Q-P,QQ=(d-PP*PP)/Q;
 if(QQ*Q!==d-PP*PP||!QQ)throw Error("quotient");
 if(QQ===(i%2?-1n:1n))hits.push(i);
 P=PP;Q=QQ;
 }
 if(hits.length||i!==L)throw Error("early norm solution");
 console.log([String(r),i,hits]);
}

```
