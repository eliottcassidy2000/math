# Smallest composite-cover cutoff versus smallest certificate modulus

This continues the [exact small-prime cutoff census](gilbreath-six-twelve-sharp-composite-cover-cutoffs.md). Fix marked candidate endpoints and their holes. A factor certificate consists of one starting phase at each **used** prime, avoids striking all endpoints at that prime, and strikes every hole somewhere. Its height is the product of its used primes, including the marked phase modulo 6. This is not the least numerical representative of the CRT class. It is the modulus of the class; unused primes need not be prescribed. At each prime at most one residue class of holes may be chosen.

An exact product recurrence uses the set K of still uncovered holes. At prime p, either omit the prime, or select an eligible strike set S for that prime and multiply the cost by p. Recursing over the remaining primes gives

```
f(p,K) = min( f(next(p),K), p * min_S f(next(p), K minus S) ).
```

The terminal cost is 1 for empty K and infinity otherwise. At a given prime, a dominated strike set can be removed: a larger eligible set costs exactly the same. This reduction is legal for minimizing product, but would not be legal for counting phases. The coverage-capacity bound in the replay only prunes branches where the sum of the independently best cover sizes is too small. CRT yields a witness by choosing the negative of each selected strike residue as starting residue. If p is not used, there is no prescribed digit at that prime. The original patterns are admissible, so omitting a prime does not create a forced endpoint divisor.

## Exact results inside the allowed prime banks

For A=1212221 and B=1222121 (post-initial-4 gaps in units of 6), the optimal factor modulus within the cutoff prime bank is 200560490130 in both cases: every prime through 31 is required. Though the two aliases differ in phase count, they agree in smallest modulus in this bank. A then B at spacing 228 needs the full primorial through 41; B then A at 192 needs the full primorial through 43. The longest observed single collar likewise needs all primes through 31. In the five extremal 13-gap words, the first, third, and fourth need their entire minimal-cutoff primorial. **The second and fifth both omit 11**. Their exact least modulus in the bank is
```
(59#)/11 = 174796395468564785370.
```
Thus the highest necessary prime can stay unchanged even while the least certificate modulus falls by an entire prime factor. Enlarging each allowed cutoff by eight changes none of the ten minima. This is not a claim of unconstrained optimality over all primes, nor of actual prime endpoints.

Append the following computation to the existing cutoff replay. It compares ten exact optima in two banks each, and checks directly that the returned residues avoid all endpoints and cover every outstanding hole.

```js
function least(E,H,y){
 const P=[];for(let p=2;p<=y;p++)if(!P.some(q=>p%q===0))P.push(p);
 const F=(1<<H.length)-1,pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};
 const G=P.filter(p=>p>=5).map(p=>{
 const row=Array.from({length:p},(_,r)=>{let s=0;if(!E.some(z=>z%p===r))for(let j=0;j<H.length;j++)if(H[j]%p===r)s|=1<<j;return s;});
 const opts=[...new Set(row)].filter((s,i,A)=>s&&!A.some(t=>s!==t&&(s&t)===s)).map(s=>[s,row.indexOf(s)]);
 return {p,opts};
 }).sort((g,h)=>Math.max(0,...h.opts.map(([s])=>pc(s)))-Math.max(0,...g.opts.map(([s])=>pc(s)))||g.p-h.p);
 const memo=G.map(()=>new Map()), trace=G.map(()=>new Map());let calls=0;
 function f(i,k){
  if(!k)return 1n;if(i===G.length)return null;
  if(memo[i].has(k))return memo[i].get(k);
  let max=0;for(let j=i;j<G.length;j++)max+=Math.max(0,...G[j].opts.map(([s])=>pc(s&k)));
  if(max<pc(k))return null;
  const {p,opts}=G[i];let best=f(i+1,k),ch=-1;calls++;
  for(let j=0;j<opts.length;j++){const [s]=opts[j];if(!(s&k))continue;const sub=f(i+1,k&~s);if(sub===null)continue;const w=BigInt(p)*sub;if(best===null||w<best){best=w;ch=j;}}
  memo[i].set(k,best);trace[i].set(k,ch);return best;
 }
 const v=f(0,F);const sel=[];if(v!==null)for(let i=0,k=F;k;i++){const j=trace[i].get(k);if(j>=0){const [s,r]=G[i].opts[j];sel.push([G[i].p,r]);k&=~s;}}
 return {cost:v===null?null:String(v*6n),sel:sel.sort((a,b)=>a[0]-b[0]),calls};
}
const expected=["614889782588491410","174796395468564785370","614889782588491410","13082761331670030","174796395468564785370","200560490130","200560490130","200560490130","304250263527210","13082761331670030"];
for(let i=0;i<cases.length;i++){
 const [{E,H},y]=cases[i];
 for(let cap of [y,y+8]){
  const a=least(E,H,cap);
  if(a.cost!==expected[i]||a.sel.some(([p,r])=>E.some(x=>x%p===r))||H.some(x=>!a.sel.some(([p,r])=>x%p===r)))throw Error([i,cap,a]);
  if(String(a.sel.reduce((b,[p])=>b*BigInt(p),6n))!==a.cost)throw Error("wrong product");
 }
}
```
