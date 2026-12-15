# A marked odd-wall witness at ordinal 2^38

Use the [shifted-row reverse-Lucas criterion](https://github.com/eliottcassidy2000/math/blob/34e4fedcbf4d5d4f57dc241400444481f672bf02/research/fermat-gilbreath-shifted-row-effective-penultimate-bound.md). It says that if the initial portion of the mod-2 half-gap row at depth q contains both `11` and `101`, then any sufficiently deep odd first failure must enter its last h+1 plateau after row q. The smaller depths are excluded if the entire witness lies inside a verified wall prefix.

**Result.** A witness at q=2^38=274,877,906,944 gives that effective delay for every odd first failure. This is 4096 times the earlier 2^26 witness. At this scale there is no need to generate the entire prime prefix or evaluate the integer difference triangle.

Let p_j denote the jth prime starting at p_1=2, and set b_i=(p_(i+3)−p_(i+2))/2 mod 2, i≥0. For a power of two q, the mod-2 row is b_i+b_(i+q). The first 31 bits are
```
q= 68,719,476,736: 0000111111111010111010101101111
q=274,877,906,944: 1111111100110101100111011011000
```
In the second row the first `11` is at index 0 and the first `101` at index 11, so the latter ends at index 13. The largest prime used by those two words is 7,877,263,558,973. The [Odlyzko verification](https://doi.org/10.1090/S0025-5718-1993-1182247-7) covers the requisite shallower depths below its 10^13 prime-value endpoint, via the normalization in the source criterion. For depths at least q+14 the marked two-word test excludes earlier plateau entry. This says nothing analogous for an even failure, and does not exclude an odd failure at greater depth.

## Exact ordinal certificate

The blocks above begin at p_(q+2), not p_q. Obtain them from exact anchors (x, pi(x)):
```
q= 68,719,476,736: x=1,870,358,531,229  pi(x)= 68,719,476,907
q=274,877,906,944: x=7,877,263,518,289  pi(x)=274,877,905,614
```
Check each pi(x) with [Lehmer's count](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-3/issue-3/On-the-exact-number-of-primes-less-than-a-given/10.1215/ijm/1255455259.pdf) and use a segmented sieve around x to get the 32 consecutive primes with their exact indices. The recurrence sifts out the a=pi(floor(x^(1/4))) smallest primes, then subtracts the remaining products of two and three primes: no products of four remain. Integer square, cube and fourth-root cutoffs are corrected in the implementation; no asymptotic estimate identifies an ordinal. The small cross-check at q=2^26 reproduces the previously recorded words at offsets 3 and 10.

```js
function setup(N=6000000){
 const C=new Uint8Array(N+1),pref=new Int32Array(N+1),p=[];
 for(let i=2;i<=N;i++){if(!C[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)C[j]=1;}pref[i]=p.length;}
 const lim=40000,S=75,T=[];T.push(Uint16Array.from({length:lim},(_,x)=>x));
 for(let s=1;s<=S;s++)T.push(Uint16Array.from({length:lim},(_,x)=>T[s-1][x]-T[s-1][Math.floor(x/p[s-1])]));
 const cache=new Map(),F=Math.floor;function root(x,d){let n=F(d===2?Math.sqrt(x):d===3?Math.cbrt(x):Math.sqrt(Math.sqrt(x)));while((n+1)**d<=x)n++;while(n**d>x)n--;return n;}
 function phi(x,s){if(x<=1||!s)return x;if(s<=S&&x<lim)return T[s][x];if(x<p[s-1])return 1;if(x<=N&&x<p[s-1]*p[s-1])return pref[x]-s+1;return phi(x,s-1)-phi(F(x/p[s-1]),s-1);}
 function pi(x){if(x<=N)return pref[x];const prev=cache.get(x);if(prev!==undefined)return prev;
 const a=pi(root(x,4)),b=pi(root(x,2)),c=pi(root(x,3));
 let sum=phi(x,a)+(b+a-2)*(b-a+1)/2;
 for(let i=a;i<b;i++){const w=F(x/p[i]);sum-=pi(w);if(i<c){const l=pi(root(w,2));for(let j=i;j<l;j++)sum-=pi(F(w/p[j]))-j;}}
 cache.set(x,sum);return sum;}
 function seg(a,b){const r=new Uint8Array(b-a+1);for(let j=0;p[j]*p[j]<=b;j++){const t=p[j];for(let i=Math.max(t*t,Math.ceil(a/t)*t);i<=b;i+=t)r[i-a]=1;}
 const ans=[];for(let i=0;i<r.length;i++)if(!r[i]&&a+i>=2)ans.push(a+i);return ans;}
 function at(offset,x,count){
  if(pi(x)!==count)throw Error("prime-count anchor "+[offset,x,count]);
  const vals=seg(x-150000,x+150000), k=vals.findIndex(v=>v>x);
  const i=k+offset+2-count-1;
  if(k<0||i<0||i+32>vals.length)throw Error("short sieve");
  return vals.slice(i,i+32);
 }
 return {pi,at,seg};
}
const {pi,at,seg}=setup();
const rows=[
 [67108864,1339478586,67108597,"00011001111010101"],
 [68719476736,1870358531229,68719476907,"0000111111111010111010101101111"],
 [274877906944,7877263518289,274877905614,"1111111100110101100111011011000"]
];
const base=seg(3,150).slice(0,32);
const gaps=p=>p.slice(1).map((x,i)=>(x-p[i])/2%2);
const head=gaps(base);
for(const [q,x,c,w] of rows){
 const primes=at(q,x,c);
 const word=gaps(primes).map((x,i)=>x^head[i]).join("");
 if(!word.startsWith(w))throw Error([q,word]);
 console.log(q,word,word.indexOf("11"),word.indexOf("101"),primes);
}
```
