# The first wild lift digit is a Frobenius-permuted evaluation code

Extend the [unramified first-lift Hasse test](https://github.com/eliottcassidy2000/math/blob/883e095f452d2f8b1dd475ef194d60a3a72cca1f/research/witt-unramified-full-packet-teichmuller-extra-digit-saving.md). Let p be odd, q=p^f, m=p^s with 1≤s<f, and common center depth v satisfy (m−1)v≥s+2. Use the q distinct residue labels for the normalized centers. Call a center a *bottleneck* if its own local inverse loses the naive amount minus s+1, i.e. if it does not improve beyond the first extra digit.

Put K=q−q/p. If f=s+1, there must be at least **q/p=m** bottleneck centers, and *any prescribed* m residues can be exactly the bottleneck set. If f≥s+2, either every center improves or there are at least **q/p+1** bottlenecks; again any prescribed set of that size is attained. For example at p=3,f=3,s=1,v=2, the worst loss 158 is either absent or occurs on at least ten local inverse charts. A depth tree cannot select which ten.

## Proof: rotate one base-p digit, without identifying the marks
Every choice of higher first digits can be expressed by Q=X^q−X+pA, with deg A<q. Conversely every A modulo p is possible: the monic polynomial lifts q simple residue roots uniquely, and the lift/residue map is bijective modulo p². By the first-lift test, the bottleneck set is the nonzero evaluation support of Q^[m]/p modulo p. The lower derivative orders cannot compete under the depth assumption. Multiplying by the units in the local inverse formula does not change the named support.

Hasse differentiation of X^k multiplies by binom(k,p^s) and lowers degree by p^s. By the binomial digit rule this coefficient is the s-th digit of k mod p. Thus the image of A^[m] consists exactly of the monomials X^d where the s-th digit of d is at most p−2 (including zero degree). No two source monomials share an output degree.

If f≥s+2, the contribution from X^q−X disappears modulo p after dividing the derivative by p. Apply the same change of label x↦x^(p^(f−1−s)) to every evaluation. On nonzero exponents this rotates the base-p exponent digits, moving digit s to the most significant position modulo q−1; the constant and evaluation at zero are unchanged. The new allowed degrees are exactly 0 through K−1. Thus, up to this *specific permutation of the named coordinates*, the vector ranges over the ordinary degree-<K Reed–Solomon evaluation code on the whole field. A nonzero polynomial has at most K−1 roots, giving the minimum support q−K+1. For any named support of minimum size, undo the permutation after taking the product of X−a through the complementary labels.

If f=s+1, no rotation is needed. The X^q−X contribution is a fixed nonzero coefficient of degree q−m=K, and the lift supplies an arbitrary polynomial below it. That is an affine coset of the same evaluation code. The exact minimum support is q−K and any prescribed support of that size is attainable by the product on its complement, scaled to the fixed leading coefficient.

For independent uniform first lift digits, the respective code or coset is uniform. Any ≤K named coordinates are jointly uniform, by elementary polynomial interpolation. In the linear case the probability that *all* centers improve past this layer is exactly q^(-K); in the affine case it is zero. This concerns named local inverse precision, not a classification of every Smith axis or global shtuka gluing.

## Checks
The replay constructs extremal supports directly over F₉ and F₂₇, then inverts the exponent rotation and the Hasse derivative on all specified coefficients.

```js
console.log((()=>{
const out=[];
for(const [f,tail] of [[2,[2,0]],[3,[1,1,0]]]){
const p=3,q=p**f,m=3,K=q-q/p,t=f-2;
const A=(x,y)=>{let o=0;for(let j=0;j<f;j++){o+=((x%p+y%p)%p)*p**j;x=Math.floor(x/p);y=Math.floor(y/p)}return o};
const neg=x=>A(x,x),scalar=(x,k)=>k===0?0:k===1?x:neg(x);
const M=(x,y)=>{const v=Array(2*f-1).fill(0);for(let i=0;i<f;i++)for(let j=0;j<f;j++)v[i+j]+=(Math.floor(x/p**i)%p)*(Math.floor(y/p**j)%p);
for(let i=2*f-2;i>=f;i--)for(let j=0;j<f;j++)v[i-f+j]+=v[i]*tail[j];
return v.slice(0,f).reduce((s,x,i)=>s+(x%p)*p**i,0)};
const pow=(a,n)=>{let s=1;for(;n;n>>=1){if(n&1)s=M(s,a);a=M(a,a)}return s};const ev=(a,x)=>a.reduceRight((s,c)=>A(M(s,x),c),0);
for(let mode=0;mode<4;mode++){
 let G=[1];for(let j=0;j<(f===2?K:K-1);j++){
 const a=(j*2+mode)%q,n=Array(G.length+1).fill(0);for(let i=0;i<G.length;i++){n[i]=A(n[i],M(neg(a),G[i]));n[i+1]=A(n[i+1],G[i]);}G=n;
 }
 const P=Array(q).fill(0),B=Array(q).fill(0);
 for(let d=0;d+m<q;d++){const l=Math.floor((d+m)/m)%p;if(l){const j=d===0?0:(d*p**t)%(q-1);P[d+m]=scalar(G[j]||0,l);B[d]=scalar(P[d+m],l);}}
 if(f===2)B[K]=1;
 const w=Array.from({length:q},(_,x)=>{if(ev(B,x)!==ev(G,pow(x,p**(f-t))))throw Error("Frobenius");return +!!ev(B,x)}).reduce((a,b)=>a+b);
 if(w!==q-(f===2?K:K-1))throw Error("support");out.push([q,w]);
}
}return out;})())
```
