# A genuine Collatz tape needs three clocks below the sharp ceiling 43

Keep the last length-67 tape at landing 4 from the [fixed-pair certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md). The [5-and-97 veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md) already replaces the original large-prime veto. The [cross-thread shared-digit test](https://github.com/eliottcassidy2000/math/blob/9eea732e7156c29d07722866a385f3e02186ab9b/research/collatz-common-exponent-shared-digit-tree-and-cycle-tests.md) also suggested checking whether a genuine tape needs more than pairwise comparisons. It does: **13, 41, 43** suffice, and the maximum prime **43** is optimal for this marked Pell square-flag model. At that ceiling, three prime reads are necessary and sufficient.

## The three-way disagreement

Retain the original admissible integrality, dyadic, and ternary exponent classes. Enumerate the actual Pell periods at the three primes. The allowed exponent masks are
```
prime  period  surviving exponents
13          7  0,1,3,4
41         42  7,13,16,19,28,34,37,40
43         42  4,10,13,16,25,31,34,37
```
The 41 and 43 masks intersect in 13,16,34,37 mod 42. These are 6 or 2 mod 7, both rejected by 13. No seam or particular rung is assumed.

## Two kinds of minimality

For every prime 5 through 41 simultaneously, the exponent
`713564407289740158698061208`
belongs to the same marked base and passes every listed square read. This is an actual exponent in the relaxation, not a fictitious assignment choosing a different representative at each prime. It need not give a legal Collatz join. The bank up to 43 contains twelve primes; for each of its 66 pairs, some member of the marked base classes passes both flags. In fact the list of survivors across the full prefix through 41 consists of 128 residue classes modulo `1644283669742402389806809088`. Thus the threshold is sharp for the fixed marked bank, not for all conceivable proof techniques or for an enhanced exact-rung filter. The length 69/75 exclusions themselves are unchanged.

## Exact replay

Take the setup through `const out=` (exclusive) in the [5-and-97 replay](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md), including its identified arithmetic dependencies. Then append:
```js
const crt=(a,m,b,n)=>{
 const h=v_gcd(m,n); if((b-a)%h)return null;
 const u=n/h, t=u===1n?0n:v_mod((b-a)/h*v_inv(m/h,u),u);
 return [a+m*t,m*u];
};
const roots=[];
for(const a of v_E)for(const b of v_ES)for(const [c,d] of ph){
 const r=crt(a,v_P-1n,b,131072n),s=r&&crt(...r,c,d);
 if(s)roots.push(s);
}
const rows=[];
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43]){
 const P=BigInt(p),sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 let x=1,y=1,d=0,M=[];
 do {
   if(sq.has(Number(v_mod((A*BigInt(y*y)+B)*F,P))))M.push(d);
   d++;[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];
 }while(x!==1||y!==1);
 rows.push([p,d,M.filter(e=>first(BigInt(e),BigInt(d)))]);
}
const join=(S,[_,d,R])=>S.flatMap(([a,m])=>R.map(b=>crt(a,m,BigInt(b),BigInt(d))).filter(Boolean));
if(roots.length!==8)throw Error('base count');
const prefix=rows.slice(0,-1).reduce(join,roots);
if(prefix.length!==128||!prefix.some(([a,m])=>a===713564407289740158698061208n&&m===1644283669742402389806809088n))throw Error('ceiling witness');
if(rows.filter(([p])=>[13,41,43].includes(p)).reduce(join,roots).length)throw Error('triple');
for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++)if(![rows[i],rows[j]].reduce(join,roots).length)throw Error('pair');
```

The same bookkeeping move does different work in different threads. The [crown calculation](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md) holds a pair intersection fixed before charging two shores. The [Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) holds mod-3 and mod-5 phases fixed across the entire initial cone. Here the single shared exponent is the marked state, and **pairwise survival is insufficient on a real reverse tape**.
