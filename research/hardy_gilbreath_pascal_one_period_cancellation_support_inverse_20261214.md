# One marked cancellation histogram recovers the dual support enumerator

The [matched-tag derivative read](https://github.com/eliottcassidy2000/abstract-structures/blob/e83e6c9784c17fb3edd7346327749e3f9088013a/abstract-concepts/pascal-wheel-matched-tag-weight-derivative.md) takes the mean from one address. The complete matched-pair histogram needs just one period to recover the entire weight enumerator. Retain the addresses and it recovers even the support enumerator.

Let p be odd and let the dual code on qh sites be the q repeated copies of a small code D on h addresses, q≥2. Use the uniform distribution on rootless primal words, assumed nonempty. At each address i fix one pair drawn from two distinct replicas. Write X_i=1 if the marked colors add to zero and 0 otherwise. Let W(z)=Σ_(y∈D) z^wt(y), z=(−1/(p−1))^q, and set
```
A(u) = 1+(u−1)/(p−1),
B(u) = 1+(p−1)(u−1).
```
Then the full generating function of C=Σ_i X_i is
```
E[u^C] = A(u)^h · W(z B(u)/A(u))/W(z).
```
This is interpreted polynomially when A vanishes. More generally
```
E[∏_i u_i^(X_i)] =
  (1/W(z)) Σ_(y∈D) z^wt(y) ∏_(i:y_i=0) A(u_i) ∏_(i:y_i≠0) B(u_i).
```

**Proof.** In the repeated-code Fourier count a pair of unmarked nonzero colors has character mean 1 at a zero dual coordinate and (p−1)^−2 otherwise. Restricting those two colors to cancel makes the character identically 1 and contributes proportion 1/(p−1). Weight cancellation by u, which adds (u−1) times this restricted mean. Relative to the unmarked pair, that multiplies its local factor by A or B, respectively. Distinct addresses use disjoint sites, so the factors multiply. Dividing by the unmarked rootless count then gives both identities. In particular B is a formal Fourier factor, not a probability generating law by itself.

**Exact inverse.** A and B are linearly independent for odd p. Thus the h+1 polynomials A^(h−j)B^j are a basis: after division by A^h a vanishing combination is a polynomial in the nonconstant Möbius function B/A. The coefficients in this basis give z^j times the dual weight counts divided by W(z). The j=0 coefficient is 1/W(z), so normalization requires no separate unmarked count. With addresses retained, tensoring the two-element basis {A,B} gives the count for every individual dual support. In particular summing the decoded counts on supports contained in S gives p to the dimension of the shortened dual code on S, and therefore the rank of the columns on S in a generator matrix of the small primal code D^⊥ is |S| minus that dimension. This is an exact finite inverse, not a stability or sample-size bound.

Taking t derivatives of the normalized marked statistic gives the lower-budget result: for distinct addresses in a set S,
```
E[∏_(i∈S) ((p−1)X_i−1)/(p(p−2))] =
  (1/W(z)) Σ_(y: S⊆supp(y)) z^wt(y).
```
Summing this over t-subsets of addresses gives z^t W^(t)(z)/(t! W(z)). The t=1 case is the original derivative read. Retaining only the number of cancellations erases address labels, not the size histogram.

In the nine-site ternary codimension-two wheel, the histogram for zero, one, two and three cancellations is (10,12,24,16) out of 62. The full histogram records more than the single-pair mean 36/62. The inverse gives W(v)=1+6v²+2v³. Nothing here assigns probabilities to real-prime blocks.

**Replay:** compare all 22 possible marked patterns across five small code banks with literal nonzero-word enumeration.

```js
const bin=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;};
let checked=0,examples=[];
for(const [p,L,s] of [[3,3,1],[3,9,1],[3,9,2],[3,9,3],[5,5,1]]){
 let h=1;while(h<s)h*=p;const q=L/h,K=BigInt(p-1), H=Array(1<<h).fill(0n);
 const b=Array.from({length:L},(_,i)=>Array.from({length:s},(_,j)=>bin(i,j)%p));
 const dual=[];
 for(let j=0;j<p**s;j++){
  let x=j,coeff=[];for(let i=0;i<s;i++){coeff.push(x%p);x=Math.floor(x/p);}
  dual.push(b.slice(0,h).map(a=>a.reduce((sum,v,i)=>sum+v*coeff[i],0)%p));
 }
 for(let j=0;j<(p-1)**L;j++){
  let x=j,col=[];
  for(let i=0;i<L;i++){col.push(1+x%(p-1));x=Math.floor(x/(p-1));}
  if(!b[0].every((_,k)=>col.reduce((sum,v,i)=>sum+v*b[i][k],0)%p===0))continue;
  let mask=0;for(let i=0;i<h;i++)if((col[i]+col[i+h])%p===0)mask|=1<<i;
  H[mask]++;
 }
 for(let mask=0;mask<H.length;mask++){
  let sum=0n;
  for(const y of dual){
   let prod=1n;
   for(let i=0;i<h;i++){
    const nz=y[i]!==0;
    prod*=(nz?-1n:K)**BigInt(q-2);
    prod*=(mask>>i)&1?K:(nz?-1n:K)*(K-1n);
   }
   sum+=prod;
  }
  if(sum!==BigInt(p)**BigInt(s)*H[mask])throw Error('histogram');
  checked++;
 }
 if(p===3&&L===9&&s===2){
  let a=Array(h+1).fill(0);
  H.forEach((n,i)=>{a[i.toString(2).replaceAll("0","").length]+=Number(n);});
  examples.push(a);
 }
}
console.log({checked,examples});
```
