# Exact two-tile exchanges: six holes and one reversible template

Take a full coset tiling of the nonzero width-eight wheel, with distinct eighth-power colors for 1 through 8. Delete two tiles and replace them by two distinct tiles outside the original step coset. At **p=3617**, such an exchange leaves **at least six holes**. Equality, up to common dilation and ordering, is just **remove the steps {7,10} and insert {5,14}**. For every transversal prime p>131072, the minimum is again six, and every equality case is a dilation of that template **or its reverse**, in a direction fixed by the prime. The forward template applies iff 10/7 is an eighth power; the reverse iff 14/5 is an eighth power. They cannot both apply, since their ratio product is 4, a nontrivial color. In fact exactly one applies at every transversal prime. Writing a for the log color of 2, its quadratic character is trivial (p≡1 mod 8), so a is even. The four distinct colors of 1,2,4,8 force a∈{2,6} and exhaust the even colors. If b is the log color of 3, the odd colors b,b+a are used by 3 and 6. The two remaining odd colors, those of 5 and 7, also differ by ±a, which gives exactly one of the two required eighth-power relations. At 3617 only the forward template applies.

This complements [Fermat's free three-hole exclusion](https://github.com/eliottcassidy2000/math/blob/f6f31f8bf7d4b279df32e5beb87de05a9cb8436e/research/fermat-gilbreath-3617-free-three-hole-wheel-rigidity.md): four holes are sharp via a single exchange, but a genuine two-tile exchange cannot attain four or five. This extends [Parmenides's 3617 all-ratio cut](https://github.com/eliottcassidy2000/abstract-structures/blob/b7058dc4604cf604830e62da806161fcc6968599/concepts/guarded-computation/gilbreath-3617-two-three-tile-ratios-and-prefix-relocation.md) in a different direction: his result pins the physical prefix, while this classifies freely positioned equality cases and works across primes. It does not classify unrestricted larger exchanges or prove Gilbreath. If a restored bank with a legal prefix is two exchanges away, at least six of the extra prefix sites must be used.

## Why the replay is finite independently of p

For p>64, distinct marks x,y give intersection count floor(8/max(a,b)) if y/x=a/b is a reduced ratio of tile indices, and zero otherwise. The rational ratio is unique because the positive products of two indices are at most 64. Four contacts occur only at ratio 2 or 1/2; call one such contact an anchor. One invader cannot have two anchors: the two deleted marks would differ by 4 or its inverse and therefore have different colors. Thus an invader covers at most six deleted sites, or at most four if unanchored. To leave at most six of the sixteen old sites uncovered, at least one invader must be anchored.

Normalize deleted marks to 1,r. With two anchored invaders some cross-contact must occur, since two same-mark anchors alone cover at most eight. If they are anchored to the same deleted tile, a hit on the other tile is still necessary. Either way r is a product of 2 or 1/2 and one index ratio (allow reciprocal, by renaming the old tiles). If only one invader is anchored, the other must cover two sites in each old tile: its two reduced ratios have maximum numerator/denominator 3 or 4, so r lies among quotients of such ratios. This gives the finite list R below. The other invader must contact an old tile, so it too is in the displayed finite menu B.

Candidates for r have rational numerators and denominators at most 16. A generated step has both at most 128. All comparisons between multiplied indices then agree with rational equality whenever p>8·128². Exhaust those rational configurations, ruling out any new tile equal to an old one; the only survivors are the two displayed templates, and each invader is automatically outside whenever its template's deleted marks share color, since it is twice or half one of them. For 3617 the separate direct modular replay checks all possible normalized second deletions and all anchored-plus-contact invaders, without using the large-prime cutoff.

```js
function rational(){
const gcd=(a,b)=>b?gcd(b,a%b):a,F=(a,b=1)=>{const g=gcd(a,b);return [a/g,b/g];},M=([a,b],[c,d])=>F(a*c,b*d),I=([a,b])=>[b,a],K=x=>x.join('/'),Q=x=>x[0]/x[1],uniq=L=>[...new Map(L.map(x=>[K(x),x])).values()], a=[F(2),F(1,2)], j=Array.from({length:8},(_,i)=>F(i+1)), small=uniq(j.flatMap(x=>j.map(y=>M(x,I(y))))), pair=small.filter(x=>Math.max(...x)===3||Math.max(...x)===4);
const R=uniq([...a.flatMap(x=>small.map(y=>M(x,y))),...pair.flatMap(x=>pair.map(y=>M(x,I(y))))]).filter(x=>Q(x)>1);
const T=x=>j.map(y=>K(M(x,y))), val=[];
for(const r of R){const D=new Set([...T(F(1)),...T(r)]);if(D.size!==16)continue;
const A=uniq([...a,...a.map(x=>M(x,r))]),B=uniq([...small,...small.map(x=>M(x,r))]);for(const x of A)for(const y of B){
if([x,y].some(z=>K(z)==='1/1'||K(z)===K(r))||K(x)===K(y)||(A.some(z=>K(z)===K(y))&&Q(x)>Q(y)))continue;
const U=new Set([...T(x),...T(y)]),h=[...D].filter(z=>!U.has(z));if(h.length<=6)val.push([K(r),...[x,y].sort((a,b)=>Q(a)-Q(b)).map(K),h.length]);
}}
return [R.length,val];}function wheel(){
const p=3617,N=452,T=x=>Array.from({length:8},(_,j)=>x*(j+1)%p);
function pw(x,n){let r=1;for(;n;x=x*x%p,n>>=1)if(n&1)r=r*x%p;return r;}
const I=T(1).map(i=>pw(i,p-2)),out=[];
for(let r=2;r<p;r++)if(pw(r,N)===1){
 const D=new Set([...T(1),...T(r)]),A=[...new Set([2,1809,2*r%p,1809*r%p])];
 const B=[...new Set([...D].flatMap(x=>I.map(i=>x*i%p)))].filter(x=>pw(x,N)!==1);
 for(const a of A)for(const b of B)if(a!==b&&(!A.includes(b)||a<b)){
  const u=new Set([...T(a),...T(b)]),h=[...D].filter(x=>!u.has(x)).length;
  if(h<=6)out.push([r,Math.min(a,b),Math.max(a,b),h]);
 }
}
return out;
}
const R=rational(),W=wheel();
if(JSON.stringify(R)!=='[38,[["10/7","5/7","2/1",6],["14/5","7/5","2/1",6]]]')throw Error(JSON.stringify(R));
if(JSON.stringify(W)!=='[[2585,2,3101,6],[3256,1809,2895,6]]')throw Error(JSON.stringify(W));
console.log(R,W);
```
