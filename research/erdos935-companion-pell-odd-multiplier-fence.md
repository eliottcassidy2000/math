# The odd-multiplier fence on the remaining 2p Pell rail

On Littlewood's remaining rail, $n=4P_{2j}^2$, $n+2=2A_{2j}^2$, and $n+1=A_{4j}$, where $(1+\sqrt2)^r=A_r+P_r\sqrt2$. Write $E=$ {3,5,7,11,13,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89}. The center has **at least $1+\sum_{\ell\in E}v_\ell(j)$ distinct odd primes of odd valuation**. Hence a kernel $2p$ on this rail forces $j$ to avoid all 22 primes in $E$. This is an all-index exclusion for those primes, not a computation up to a bound on $n$. It does not settle the other indices or #935.

## Keeping the old and new factors distinct

For any odd prime $q\mid A_{4d}$, the reduction $u=1+\sqrt2$ satisfies $u^{8d}=-1$ and its multiplicative order has 2-adic valuation $4+v_2(d)$. At an inert prime $u^{q+1}=-1$ and $q\equiv3,5\pmod8$, which would give order with 2-adic valuation at most 3. At a split prime the order divides $q-1$. Thus $q\equiv1\pmod {2^{4+v_2(d)}}$.

If $\ell$ is odd, $A_{4d\ell}/A_{4d}=Q_\ell(A_{4d})$, where $Q_\ell(x)=T_\ell(x)/x$ and $T_\ell$ is the Chebyshev polynomial. The constant coefficient of $Q_\ell$ is $(-1)^{(\ell-1)/2}\ell$ (take the coefficient of $x$ in the Chebyshev recursion), so the gcd of the quotient and the old term divides $\ell$. For $\ell\in E$, $\ell\not\equiv1\pmod {16}$, hence this gcd is one. The starting $A_{4d}$ never is a square: otherwise $x^4-2P_{4d}^2=1$ with $x>1$ odd, and factoring $x^4-1$ shows $x^2-1$ is a square (every odd prime exponent is even since the two factors have gcd 2; its exponent at 2 is also even since $v_2(x^2+1)=1$). This is impossible. Remove the $E$-part of $j$ first, then put each marked prime back one at a time, with repeats. Each nonsquare quotient in the next lemma adds a new odd-valuation prime without changing any prior valuations.

## Exact nonsquare certificate for the quotients

The reproducible JavaScript below uses only exact integers. For each index multiplier it constructs the polynomial part $S(x)/D$ of the formal square root at infinity. If $S-1>0$ and $(S-1)^2<D^2Q_\ell<(S+1)^2$ while $D^2Q_\ell\ne S^2$, then the radius-one open interval around the integer $S(x)$ contains no integer value of $D\sqrt{Q_\ell(x)}$. In particular $Q_\ell(x)$ is not an integer square. The four positivity checks apply to the entire ray from the displayed threshold by expanding at that threshold and checking a positive constant and nonnegative other coefficients. Earlier companion terms are checked by exact integer square root. The recurrence for the tested inputs is $A_0=1,A_4=17,A_{4(d+1)}=34A_{4d}-A_{4(d-1)}$.

Threshold pairs (multiplier, first certified-by-ray index d): [[3,1],[5,1],[7,1],[11,1],[13,1],[19,1],[23,2],[29,1],[31,2],[37,2],[41,2],[43,4],[47,4],[53,2],[59,5],[61,2],[67,6],[71,6],[73,3],[79,7],[83,7],[89,4]].

```javascript
const L=Array.from({length:98},(_,i)=>i+3).filter(l=> l%16!==1&&Array.from({length:Math.floor(Math.sqrt(l))-1},(_,i)=>i+2).every(k=>l%k));
const add=(a,b,sgn=1n)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+sgn*(b[i]??0n));
const mul=(a,b)=>a.reduce((s,u,i)=>add(s,[...Array(i).fill(0n),...b.map(v=>v*u)]),[]);
const tr=(a,b)=>a.reduceRight((s,u)=>add(mul(s,[b,1n]),[u]),[]);
const strict=a=>a[0]>0n&&a.every(x=>x>=0n);
let T=[[2n],[0n,2n]];for(let i=2;i<=100;i++)T.push(add(mul([0n,2n],T[i-1]),T[i-2],-1n));

const A=1n<<400n;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(a,b)=>(a%b+b)%b;

let out=[];
for(const l of L){const Q=T[l].slice(1).map(x=>x/2n);let m=(l-1)/2,s=Array(m+1).fill(0n);s[m]=(2n**BigInt(m))*A;
for(let j=m-2;j>=0;j-=2){let k=m+j,top=Q[k]*A*A-(mul(s,s)[k]??0n);if(top%(2n*s[m])) throw Error("precision");s[j]=top/(2n*s[m]);}
const g=s.reduce((v,w)=>gcd(v,w),A),d=A/g;s=s.map(x=>x/g);const q=Q.map(x=>x*d*d);
const err=add(q,mul(s,s),-1n),sgn=err.slice().reverse().find(x=>x!==0n)>0n?1n:-1n;
const lo=add(s,[-1n]),hi=add(s,[1n]), polys=[lo,add(q,mul(lo,lo),-1n),add(mul(hi,hi),q,-1n),err.map(x=>x*sgn)];
const evalp=(u,x)=>u.reduceRight((a,v)=>a*x+v,0n);
let b=17n,prev=1n,j=1;
while(!polys.every(P=>strict(tr(P,b)))){
 const z=evalp(Q,b);let a=0n,c=1n<<BigInt(z.toString(2).length);
 while(c-a>1n){const w=(a+c)>>1n;if(w*w<=z)a=w;else c=w;}
 if(a*a===z)throw Error("square at "+l+" "+j);
 [prev,b]=[b,34n*b-prev];j++;
 if(j>50)throw Error("cutoff");
}
out.push([l,j]);
}
console.log(JSON.stringify(out));
```

This extends the $3,5$ exclusion in [Littlewood's remaining-rail classification](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md). The structural point is to keep the whole chain of coprime quotients: a scalar radical-size bound alone does not retain which odd valuations are forced on disjoint index layers.
