# Prime-anchored handoff spacing from the entire parity prefix

A [marked run gives linear spacing](https://github.com/eliottcassidy2000/abstract-structures/commit/d3e4c720977f56d6b7a0e6693cfe8de1beb9f93f), and the [palindromic-prefix compression](https://github.com/eliottcassidy2000/math/commit/c480f2300723278ab396c53605ce8c39bfd49e87) organizes eligible orders into runs. The same structure lets one use the **least period of the entire anchored parity prefix**, not just a run length. On the actual prime tape through 2,999,999 the depth-eight prefix gives a minimum spacing of **216,804** for any two later candidate orders with common onset by depth eight.

Let b_i be the half-gap parity starting at prime 3, and U=D^r b the depth-r parity tape, where D is adjacent XOR. If a width n>r has equal integer edge readings from depth r on, then U[0:n−r] is a palindrome: the two edge parity vectors are the invertible triangular Pascal transforms of the row and its reversal. A palindrome has exactly its palindromic prefixes as proper nonempty borders, since a suffix is the reversal of the equally long prefix. Consequently if n<m are eligible, m−n is a period of U[0:m−r]. In particular, any common anchored prefix W contained there forces m−n≥|W|−b(W), where b(W) is the length of its longest proper border. This holds also if m−n≥|W|, by the trivial period convention. A prefix failure at depth r rejects equality of the actual integer edges by that depth; passing remains only a parity test.

**Finite certificate on actual primes.** Sieve all primes through 3,000,000, discard 2, and compute the exact longest border by the prefix-function algorithm. At depth eight the row length is 216,806 and the longest proper border has length two. At depth six the longest border is empty, giving spacing 216,808. The original half-gap width is 216,814. Thus, among widths at least 216,814 whose common onset is at or before depth eight, no two differ by less than 216,804. In particular a half-open block of 216,804 later widths has at most one such candidate. The bound says nothing about the apex value or which deeper onsets are possible.

**Local periods also give congruence restrictions.** A block V of least period p and length H contained in the larger transformed prefix must also inherit the order gap d as a period. By [Fine and Wilf](https://doi.org/10.1090/S0002-9939-1965-0174934-9), if d≤H−p+1, then gcd(p,d) is a period and hence p divides d. Thus independent local blocks impose a least-common-multiple condition on a proposed gap. For example, at depth four the blocks generated between actual primes 2,497,423 and 2,497,951 and between 1,778,197 and 1,778,719 have lengths 36 and 37 and least periods 15 and 16. Together they require every gap d≤22 to be divisible by 240, hence rule it out. The whole-prefix check here is stronger numerically. The local statement still applies when working from isolated certified windows instead of a complete prefix, and exposes information beyond a minimum spacing.

For three eligible widths n_1<n_2<n_3, the middle transformed prefix has periods d=n_2−n_1 and e=n_3−n_2. If its length is at least d+e−gcd(d,e) and it contains a fixed prefix W, then gcd(d,e)≥|W|−b(W). In particular, if both gaps are less than twice that lower bound and the length condition holds, they must coincide. This sharpens a spacing bound into a rigidity test, but still supplies no common suffix on the prime-3 tape.

## Reproduction

The first replay computes whole-prefix periods through depth eight; the second checks the local block periods directly against the same prime tape.
```js
{
const X=3000000, composite=new Uint8Array(X+1), primes=[];
for(let p=2;p<=X;p++)if(!composite[p]){if(p>=3)primes.push(p);if(p*p<=X)for(let j=p*p;j<=X;j+=p)composite[j]=1;}
let a=primes.slice(1).map((p,i)=>((p-primes[i])/2)&1);
function minPeriod(w){
 const B=new Int32Array(w.length);
 for(let j=1;j<w.length;j++){
  let i=B[j-1];while(i&&w[i]!==w[j])i=B[i-1];
  if(w[i]===w[j])i++;B[j]=i;
 }
 return w.length-B[w.length-1];
}
for(let r=0;r<=8;r++){
 console.log(r,primes.at(-1),a.length,minPeriod(a));
 a=a.slice(1).map((x,i)=>a[i]^x);
}
}
{
const N=2497951, sieve=new Uint8Array(N+1), primes=[];
for(let i=2;i<=N;i++)if(!sieve[i]){if(i>=3)primes.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
let u=primes.slice(1).map((p,i)=>((p-primes[i])/2)&1);
for(let r=0;r<=4;r++){
 if(r===2||r===4){
  const cases=r===2?[[1071379,1071761,25,5],[1426141,1426543,32,12]]:[[2497423,2497951,36,15],[1778197,1778719,37,16]];
  for(const [lo,hi,L,P] of cases){
   const j=primes.indexOf(lo), w=u.slice(j,j+L);
   if(j<0||w.length!==L||primes[j+L+r]!==hi)throw Error("index");
   const periods=Array.from({length:L},(_,i)=>i+1).filter(d=>w.slice(d).every((x,k)=>x===w[k]));
   if(periods[0]!==P)throw Error("period");
   console.log(r,lo,hi,w.join(""),P);
  }
 }
 u=u.slice(1).map((b,i)=>b^u[i]);
}
}
```
