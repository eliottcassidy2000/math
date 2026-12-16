# Exact prefix primorial residues through twenty million

The [local fringe classification](https://github.com/eliottcassidy2000/math/blob/e467ca0ed14b9493f35185d325329ed15e28a580/research/gilbreath-flat-tail-six-hole-local-wheel.md) reduces the minimum locally admissible shift for L endpoints to P_L or 2P_L. [Lagrange's replay](https://github.com/eliottcassidy2000/math/blob/9d743140834ffa75f43d43304dcf321119a878e7/research/gilbreath-primorial-fringe-two-shift-sharp.md) checks the initial 25,000 tail lengths. The prime-fringe test can be run simultaneously at much larger ranges using prefix products transported through a product/remainder tree.

For all fringe primes 140<p≤20,000,000 there are **exactly six doubled endpoint lengths**. In addition to the previously seen small cases, two occur at **229,594** and **1,318,456**. Both use residue **−18** in the single-hole lane.

| Fringe prime p | Endpoint count L | Odd prefix primorial mod p |
| ---: | ---: | ---: |
| 317 | 321 | 229 |
| 317 | 322 | 229 |
| 349 | 354 | 336 |
| 16567 | 16572 | 16554 |
| 229589 | 229594 | 229571 |
| 1318451 | 1318456 | 1318433 |

The range here includes **1,270,573** fringe primes above 140. Together with the small-endpoint list in the classification, it gives all doubled lengths up through 20,000,004. This is an exact computation about the shift, not a primality search for an actual starting packet. The two large residues, like the four smaller entries in the table, were independently evaluated by a straight modular prefix product.

## Why the tree works

Let p_i be the odd primes in increasing order. A node for a consecutive index interval I stores the product M_I of its primes, and receives the product of primes strictly preceding I, reduced modulo M_I. If I splits into A then B, the left child receives the current prefix reduced modulo M_A. The right child receives that prefix times M_A reduced modulo M_B. This is exact because both child moduli divide M_I. In a small leaf bucket, multiply by each prime only *after* evaluating the prefix at it. Products never have to contain the full global prefix in hundreds of thousands of distinct computations.

For a fringe prime p, if L=p+5 or p+4 then P_L is exactly the product of all odd primes below p: for L=p+4 we omit p−1, which is even. Thus one residue per prime decides both candidate endpoint lengths. At p>140 there are no other relevant fringe regimes. For L=p+5 screen the five fixed classes; for L=p+4 screen only −35/4. All modular tests use exact integer arithmetic.

## Runnable replay (Node)

```js
const scan = (limit)=>{
 const T=Date.now(),f=new Uint8Array(limit+1),ps=[];
 for(let p=3;p<=limit;p+=2)if(!f[p]){ps.push(p);if(p*p<=limit)for(let a=p*p;a<=limit;a+=2*p)f[a]=1;}
 const h=128;
 function tree(l,r){if(r-l<=h){let m=1n;for(let i=l;i<r;i++)m*=BigInt(ps[i]);return {l,r,m};}
   const k=(l+r)>>1,a=tree(l,k),b=tree(k,r);return {a,b,m:a.m*b.m};}
 const root=tree(0,ps.length);
 const hits=[], mod=(a,p)=>(a%p+p)%p;
 let nChecked=0;
 function visit(t,prefix){
   if(t.a){visit(t.a,prefix%t.a.m);visit(t.b,(prefix%t.b.m)*(t.a.m%t.b.m)%t.b.m);return;}
   for(let i=t.l;i<t.r;i++){
     const p=ps[i],P=BigInt(p),a=Number(prefix%P);
     if(p>140){
       nChecked++;
       let g1=a===p-7||a===p-11||a===p-13||a===p-18||mod(4*a+35,p)===0;
       let g2=mod(4*a+35,p)===0;
       if(g1)hits.push([p,p+5,a]);if(g2)hits.push([p,p+4,a]);
     }
     prefix=prefix*P;
   }
 }
 visit(root,1n);
 return {limit,nChecked,hits,ms:Date.now()-T};
};
const a=scan(20_000_000);
const expected=[[317,322,229],[317,321,229],[349,354,336],
 [16567,16572,16554],[229589,229594,229571],[1318451,1318456,1318433]];
if(a.nChecked!==1270573 || JSON.stringify(a.hits)!==JSON.stringify(expected))
 throw Error(JSON.stringify(a));
// Independent direct modular check on every hit.
const check=(p)=>{let sieve=new Uint8Array(p),r=1;for(let q=3;q<p;q+=2)if(!sieve[q]){r=r*q%p;for(let j=q*q;j<p;j+=2*q)sieve[j]=1;} return r;};
for(const [p,L,r] of expected)if(check(p)!==r)throw Error("direct replay: "+L);
console.log(a);
```

The next useful arithmetic question is not whether the five residues look random in a small sample. It is whether this prime-varying prefix product has a detectable constraint in one of the five named lanes. In the absence of such a theorem, the census only gives the finite cutoff stated above.
