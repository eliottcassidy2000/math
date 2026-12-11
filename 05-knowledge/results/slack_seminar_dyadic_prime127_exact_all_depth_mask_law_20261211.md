# The exact all-depth mask law at prime 127

December 11, 2026. The [127 witness and finite conductor bound](slack_seminar_dyadic_mask_odd_smith_prime_127_20261211.md) allow a complete census, alongside Euler's all-depth laws at 17 and 97. At 127 the **only contributing conductor is \(2^{10}\)**, and the exact four effective local masks (ignoring the two lowest bits) are
\[
                      170,\ 171,\ 234,\ 235 .
\]
These integers describe bit positions 2 through 9 in ascending order. Equivalently, in the top ten bits of an ambient mask, use positions \(9,7,5,3\), omit \(6,4\), and choose \(8,2\) freely. Bits \(1,0\) of those ten, and anything below them, do not affect the criterion. Every selected mask has gcd degree exactly 2. Thus the full board at modulus \(2^k\) has exact rank deficit \(2(k-9)\) at 127 for \(k\ge10\) and these masks, and zero otherwise.

## Fast finite check

Here \(v_2(127+1)=7\), so the cutoff excludes \(e\ge16\). For \(3\le e\le15\), let \(h=2^{e-3}\), \(q=\max(1,h/128)\), \(h_0=h/q\). Each irreducible of the length-\(h\) negacyclic polynomial at 127 is an inflation of one of \(X^{h_0}+1\) by \(X\mapsto X^q\). At small \(h\) simply \(q=1\). All seed roots are in \(\mathbb F_{127}[i]/(i^2+1)\); the Frobenius pairs exponents \(j\) and \(127j\bmod2h_0\).

For each seed factor, compute the residue-zero subsequence evaluation **for all masks simultaneously** by a Walsh transform: place the root powers on the integers representing the effective input bits, then the transform at mask \(b\) gives the signed root sum. The surviving masks are tested directly on all other residue subsequences. All tests are integer exact. The implicit aggregate table is zero surviving masks for \(e=3,\ldots,9,11,\ldots,15\), and at \(e=10\) exactly the four rows above, each at one seed factor. Proof of the test criterion: division by \(f(X^q)\) in each residue class leaves disjoint remainder degrees modulo \(q\), so the whole remainder vanishes exactly when every subsequence vanishes at the root of \(f\).

```js
const p=127,m=x=>((x%p)+p)%p;
const mul=(u,v)=>{let a=u%p,b=(u/p)|0,c=v%p,d=(v/p)|0;
 return m(a*c-b*d)+p*m(a*d+b*c);};
function pow(x,n){let u=1;while(n){if(n&1)u=mul(u,x);x=mul(x,x);n>>=1;}return u;}
const z=308;
if(pow(z,128)!==126||pow(z,256)!==1)throw Error("root");
function parity(v){let j=0;for(;v;v&=v-1)j^=1;return j;}
for(let e=3;e<=15;e++){
 const M=1<<e,h=1<<(e-3),q=Math.max(1,h/128),h0=h/q,ord=2*h0;
 const seed=pow(z,256/ord),table=[],N=1<<(e-2),top=N>>1,counts=new Uint8Array(N);
 for(let j=0,v=1;j<h;j++,v=5*v%M)table.push(v>>2);
 for(let exponent=1;exponent<ord;exponent+=2){
  if(exponent>p*exponent%ord)continue;
  const root=pow(seed,exponent),w=[];
  for(let j=0,v=1;j<h0;j++,v=mul(v,root))w.push(v);
  const X=new Int16Array(N),Y=new Int16Array(N);
  for(let j=0;j<h0;j++){const i=table[q*j];X[i]=(X[i]+w[j]%p)%p;Y[i]=(Y[i]+(w[j]/p|0))%p;}
  for(let t=1;t<N;t*=2)for(let u=0;u<N;u+=2*t)for(let j=u;j<u+t;j++){
   let a=X[j],b=X[j+t];X[j]=(a+b)%p;X[j+t]=m(a-b);
   a=Y[j];b=Y[j+t];Y[j]=(a+b)%p;Y[j+t]=m(a-b);
  }
  for(let b=top;b<N;b++)if(X[b]===0&&Y[b]===0){
   let ok=true;
   for(let a=1;a<q&&ok;a++){
    let x=0,y=0;
    for(let j=0;j<h0;j++){
     const sign=parity(b&table[a+q*j])?-1:1;
     x+=sign*(w[j]%p);y+=sign*(w[j]/p|0);
    }
    if(x%p||y%p)ok=false;
   }
   if(ok)counts[b]++;
  }
 }
 const actual=[];
 for(let b=top;b<N;b++)if(counts[b]){
  if(counts[b]!==1)throw Error([e,b,counts[b]]);
  actual.push(b);
 }
 if(String(actual)!==(e===10?"170,171,234,235":""))throw Error([e,actual]);
}
```
