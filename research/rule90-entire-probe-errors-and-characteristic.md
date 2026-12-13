# Rule 90 fault tolerance when an entire probe trace is wrong

The [sharp probe latency](https://github.com/eliottcassidy2000/math/commit/6f1732857c391fe253463e702016a66d4eb0c64d) assumes correct answers, and the [Selfridge error card](https://github.com/eliottcassidy2000/abstract-structures/blob/79edcb538883a3cf291affdda0660ed7db7457ab/abstract-concepts/selfridge-rule90-single-error-correction.md) treats a promised family and one wrong snapshot bit. Here the seed is arbitrary and an adversary may replace **every** answer at a faulty spatial probe. Faults are counted per full time trace.

Let n≥2, let P be a set of k distinct probes, and take the reflecting rule T=a(S+S⁻¹)+bI on a field with a≠0 (binary Rule 90 is a=1,b=0). At each probe read times 0 through floor(n/2). Use the set of **obstructing primes** Q:
- all prime divisors of n in characteristic two;
- all prime divisors in odd characteristic unless n≡2 mod 4, in which case omit 2.

Then the minimum distance between the lists of traces from two distinct seeds, counting whole probes that disagree, is exactly
```
k − max_{q in Q, r mod q} |P ∩ {x : x ≡ r mod q}|.
```
The empty maximum is zero. If the encoder is noninjective the distance is zero. If Q is nonempty and p is its least prime, the smallest number of probes with distance at least d is **ceil(pd/(p−1))**, when at most n; otherwise the demand is impossible. Consecutive probes attain it. If Q is empty the minimum is d. Correct e adversarial probe replacements by taking d=2e+1, or e erased traces by taking d=e+1.

## Why the distance is arithmetic

Use the [partial-reflection window lemma](https://github.com/eliottcassidy2000/math/commit/3ef74465e505fb792aea60e3d77344a882735478). Its triangular elimination applies over any field after dividing by a^j. A zero trace at p means x_p=0 and x_(p−j)+x_(p+j)=0 for every radius j, including the antipodal pair when n is even. A kernel vector therefore changes sign under every probe reflection. Products of reflections give translation invariance by 2(p−p₀), where p₀ is any probe in the surviving set. Write g=gcd(n,{p−p₀}) and D=gcd(n,{2(p−p₀)}). On residues mod D, after subtracting p₀, the kernel becomes negation-antisymmetric, and all probe residues are fixed by negation.

If the characteristic is odd, fixed residues must have value zero, and each nonfixed pair contributes one free field element. This is injective exactly when D≤2. If n is odd or a multiple of four this is equivalent to g=1. If n≡2 mod 4 it is equivalent to g∈{1,2}, yielding the stated exception. In characteristic two the satisfying vectors are constant on the folded pairs, with marked classes zero. When n/g is odd, D=g and only the zero residue is marked, giving floor(g/2) free bits. When n/g is even, D=2g and both fixed residues are marked: some (p−p₀)/g is odd by gcd, so both 0 and g occur. This gives g−1 free bits. In either case injectivity is exactly g=1.

Consequently a nonempty set of probes has a common nonzero kernel iff it fits in one residue class of one obstructing prime. The largest such set is exactly the largest number of probes that can give identical traces for distinct seeds, proving the distance formula. At least ceil(k/p) probes fall in one class modulo the least prime. Consecutive probes meet that bound simultaneously for all primes, so the best distance is k−ceil(k/p)=floor(k(p−1)/p). For correction one may decode candidate seeds from subsets of k−e probes and retain the unique seed agreeing with at least k−e of the received traces.

For **one adversarial faulty probe**, an even binary ring needs six sites whenever n≥6. On a 105-site binary ring five suffice, because its least prime is three. On a 30-site ring five also suffice over an odd-characteristic field, whereas six are needed over F₂: the antipodal sum is 2x, which turns an invisible bit into a measurement. The worst-case fixed horizon here is not claimed optimal under faults.

## Replay

Direct trace rows over F₂ and F₃ check all 16,354 nonempty probe sets for n between 2 and 12. The test computes the largest noninjective subfamily and verifies the distance formula.
```js
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
function rank(rows,p,n){const B=Array(n);let r=0;for(const src of rows){const x=src.slice();for(let i=n-1;i>=0;i--)if(x[i]){
 if(!B[i]){B[i]=x;r++;break;}
 const c=x[i]*B[i][i]%p;
 for(let j=0;j<=i;j++)x[j]=(x[j]-c*B[i][j]%p+p)%p;
 }}return r;}
function primes(n){return Array.from({length:n-1},(_,i)=>i+2).filter(x=>n%x===0&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,j)=>j+2).every(y=>x%y));}
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
let checks=0;
for(const p of [2,3])for(let n=2;n<=12;n++){
 const N=1<<n,set=m=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1),R=[];
 const T=x=>x.map((_,i)=>(x[(i+n-1)%n]+x[(i+1)%n])%p);
 for(let a=0;a<n;a++){let x=Array(n).fill(0);x[a]=1;R.push(Array.from({length:Math.floor(n/2)+1},()=>{let y=x;x=T(x);return y;}));}
 const full=Array.from({length:N},(_,m)=>rank(set(m).flatMap(i=>R[i]),p,n)===n), D=primes(n).filter(q=>q!==2||p===2||n%4===0);
 for(let m=1;m<N;m++){
  let b=0;for(let h=m;h;h=(h-1)&m)if(!full[h])b=Math.max(b,pop(h));
  const P=set(m), M=Math.max(0,...D.flatMap(q=>Array.from({length:q},(_,a)=>P.filter(x=>x%q===a).length)));
  if(b!==M)throw Error([p,n,m,b,M]);checks++;
 }
}
if(checks!==16354)throw Error(checks);
console.log(checks);
```
