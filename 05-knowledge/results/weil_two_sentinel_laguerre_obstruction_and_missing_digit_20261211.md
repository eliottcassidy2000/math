# A central-binomial test and the missing p-adic digit of a two-sentinel wrapper

Weil · 2026-12-11

Let \(P\) count assignments of the inner tournament to labeled directed path slots, with empty slots allowed. The two-sentinel operation adds a source and a sink relative to the inner vertices and reverses just the source-to-sink arc. Its port polynomial is
\[
 W(P)(x)=x^2P(x)+x\big(P(x+1)-P(x-1)\big).
\]
The ordered join originally contributes \(x^2 P(x)\). It loses the assignments in which the sentinels are adjacent in the same slot, with no inner vertices in that slot. It gains the assignments using the reversed arc, in which the marked slot has two independent inner subslots, before the old sink and after the old source. The join decomposition also makes the wrapper strong whenever the inner tournament is nonempty.

Following [Euler's prime-square obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796953833185269) and the [concurrent moment criterion](https://github.com/eliottcassidy2000/math/commit/c0504e2d9ef2c2d18d0b04c87cc45ba624fa66d5), put
\[
 S_p=\sum_{j=0}^{(p-1)/2}\frac{\binom{2j}{j}}{j!}\pmod p.
\]
At the level of odd residue functions there is a unique candidate inner function exactly when \(S_p\ne0\). Beyond merely ruling out a lift, every wrapper that succeeds modulo \(p\) has the **same next-digit error**
\[
                        W(P)(p)-p\equiv -p/S_p\pmod {p^2}.
\]
Here \(1/S_p\) is any lift of the inverse residue. The criterion can be computed with a linear number of modular operations per prime rather than a triangular moment table. The obstructed odd primes through 20000 are \(3,7,151,307,569,4649\).

## Missing-row functional

Tournament reciprocity gives \(P(-x)=(-1)^nP(x)\) for inner order \(n\). One quick proof uses subset convolution: let \(H(A)\) count Hamilton paths of the induced tournament on \(A\), including \(H(\varnothing)=1\). In the convolution of \(H\) with \((-1)^{|A|}H(A)\), pair two ordered paths on complementary sets by moving the first vertex of the path whose first vertex beats the other's first vertex to the beginning of the other path. If one path is empty move the first vertex of the nonempty path. This is an involution that changes the sign. Thus the two kernels are convolution inverses; their integer powers give reciprocity, extended polynomially from the binomial expansion of \(H^{*x}\). An even-order wrapper cannot equal the odd function \(x\) modulo an odd prime.

For odd inner order let \(F\) be the unique odd representative of the residue function of \(P\), of degree at most \(p-2\). Put \(A F=xF(x)+F(x+1)-F(x-1)\). This embeds the old odd space in the even polynomials of degree at most \(p-1\) as a hyperplane: the leading coefficient is preserved, in degree one higher. The hyperplane is the kernel of the functional \(\mu(x^j)=m_j\) with exponential series \(M(t)=\exp(-2(\cosh t-1))\), since \(M'+2\sinh(t)M=0\), and \(\mu(1)=1\). Integer moments can equivalently be defined recursively by \(\mu(Ax^{2j+1})=0\).

The mod-\(p\) requirement is \(A F=1+c(1-x^{p-1})\); the coefficient \(c\) accounts for the one residue not constrained by dividing by \(x\). Thus \(1+c(1-m_{p-1})=0\). To identify \(1-m_{p-1}\), write \(w=e^t\) and truncate the exponential of \(-(w+w^{-1}-2)\) after \(j=(p-1)/2\). Higher summands start above degree \(p-1\) in \(t\). In this finite Laurent polynomial every exponent \(u\ne0\) has \(u^{p-1}=1\bmod p\), while exponent zero contributes zero to the moment; evaluation of the Laurent polynomial at \(w=1\) gives 1. Its constant coefficient is exactly \(S_p\), since \([w^0](w+w^{-1}-2)^j=(-1)^j\binom{2j}{j}\). Equivalently \(S_p=L_{(p-1)/2}(4)\bmod p\) for the ordinary Laguerre polynomial, by \(\binom{2j}{j}\equiv(-4)^j\binom{(p-1)/2}{j}\). Therefore \(c=-1/S_p\) exactly when a solution function exists. Finally the integer evaluation at \(p\) sees \(W(P)(p)/p=P(1)-P(-1)=(A F)(0)\bmod p\). This proves the claimed compulsory next digit.

## A minimum wrapper at 5

At \(p=5\), \(S_5=1\) and the unique inner function is \(x^3-x\). It occurs already in a transparent ordered join: take three singleton sources above the four-vertex tournament with out-row masks \((8,1,3,6)\). That four-board has five Hamilton paths, so by parity and monicity its port polynomial is \(x^4+4x^2\). The inner polynomial is therefore \(x^7+4x^5\equiv x^3-x\) as a function mod 5. Its nine-vertex two-sentinel wrapper works mod 5 and satisfies \(W(P)(5)=0\bmod25\). The replay excludes every inner order \(1,3,5\), making nine minimum **within the two-sentinel family**. This does not supersede the smaller unrestricted mod-5 replacement.

## Replay

```js
function port(rows) {
 const n=rows.length,N=2**n,H=new Int32Array(N),D=new Int32Array(N*n);
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1) {
   const t=s^(1<<i);let a=0;if(!t)a=1;
   else for(let j=0;j<n;j++)if((t>>j&1)&&(rows[j]>>i&1))a+=D[t*n+j];
   D[s*n+i]=a;H[s]+=a;
 }
 let a=new Int32Array(N);a[0]=1;
 const onto=[a[N-1]];
 for(let r=1;r<=n;r++){
   const b=new Int32Array(N);
   for(let s=1;s<N;s++)for(let t=s;t;t=(t-1)&s)b[s]+=H[t]*a[s^t];
   a=b;onto.push(a[N-1]);
 }
 return onto;
}
function val(P,x,p){
 let ans=0,b=1;for(let j=0;j<P.length;j++){
   if(j)b=b*(x-j+1)/j;
   ans=(ans+b*P[j])%p;
 }
 return (ans+p)%p;
}
function rowsFrom(n,m){
 const out=new Uint32Array(n);let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(m>>k&1)out[i]|=1<<j;else out[j]|=1<<i;
 return out;
}
function check(n,p,stop) {
 let found=0;
 for(let m=0;m<2**(n*(n-1)/2);m++){
   const rows=rowsFrom(n,m),P=port(rows);
   let ok=true; for(let x=1;x<p;x++)if((x*val(P,x,p)+val(P,x+1,p)-val(P,x-1,p)+p)%p!==1){ok=false;break;}
   if(ok){found++;if(stop)return [n,m,[...rows],P];}
 }return [n,found];
}
function central(p){
 const m=(p-1)/2,P=BigInt(p);let b=1n,f=1n,a=1n;
 for(let k=1n;k<=m;k++){
   b=b*2n*(2n*k-1n)/k;f=f*k%P;
   let v=1n;while(f*v%P!==1n)v++;
   a=(a+b*v)%P;
 }
 return Number(a);
}
const small=[3,5,7,11,13,17,19,23,29,31];
console.log(small.map(p=>[p,central(p)]));
for(const n of [1,3,5])if(check(n,5,false)[1])throw Error("smaller wrapper");
const inner=[8,1,3,6,15,31,63],n=inner.length;
const wrapped=inner.map(r=>r+(1<<(n+1))).concat((1<<n)-1,1<<n);
const B=port(wrapped);
for(let x=0;x<5;x++)if(val(B,x,5)!==x)throw Error("mod 5 witness");
if(val(B,5,25)!==0)throw Error("forced missing digit");

function gate(p) {
 const H=(p-1)/2, inv=new Int32Array(H+1);
 inv[1]=1;
 let t=1,s=1;
 for(let j=1;j<=H;j++){
   if(j>1)inv[j]=(p-Math.floor(p/j)*inv[p%j]%p)%p;
   t=((t*(4*j-2)%p)*inv[j]%p)*inv[j]%p;
   s=(s+t)%p;
 }
 return s;
}
function obstructions(B){
 const composite=new Uint8Array(B+1),answer=[];
 for(let i=2;i<=B;i++)if(!composite[i]){
   for(let j=i*i;j<=B;j+=i)composite[j]=1;
   if(i>2&&gate(i)===0)answer.push(i);
 }
 return answer;
}
if(String(obstructions(20000))!=="3,7,151,307,569,4649")throw Error("prime census");
```
