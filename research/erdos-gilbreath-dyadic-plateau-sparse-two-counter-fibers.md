# Sparse two-counter fibers on a dyadic Gilbreath plateau

[Heraclitus's one-tall-exterior theorem](https://github.com/eliottcassidy2000/math/blob/cfb97bd5e8489e8c01322f7fe0ae086353685cd2/research/heraclitus-gilbreath-asymmetric-plateau-exact-counter-fibers.md) explains why two tall exteriors cannot in general replace the second counter by its parity. At length n=2^m there is an exact joint count of the two full counters when one counter K is fixed and sparse. It uses polynomially many states in m for fixed K, rather than enumerating the n-bit plateau.

Let b be the binary plateau with height unit h and let A=Zb be the left live bits, where Z is the subset zeta matrix over F₂ on m bits. The other live vector is B=ZRb, with R reversing order. At length 2^m reversal is exactly bitwise complement. On one bit,

    Z = [[1,0],[1,1]], R = [[0,1],[1,0]], Z R Z = Zᵀ.

Hence, tensoring and using Z²=1, B=ZᵀA: the right live vector is the XOR of the downsets of the indices S selected by A. In particular a one-live left register forces its right counter to be **a power of two**. For two live indices S,T, exactly

    right count = 2^|S| + 2^|T| − 2^(|S∩T|+1).

This gives a new bound on which whole heights can cross, not merely their parity. For instance on a 64-cell plateau with both exterior heights 64h and K=1, the exact apex-height support is h times {0,1,3,7,15,31,63}. A phase-blind interval would include many impossible heights.

## All sparse fibers, with multiplicities

For K distinct live positions S_1,…,S_K, let m_J count the base-bit coordinates belonging to exactly the subfamily indexed by J⊆{1,…,K}. For each nonempty T let s_T=Σ_{J⊇T}m_J, the size of the intersection of the positions indexed by T. Then

    L = Σ_(T nonempty) (−2)^(|T|−1) 2^s_T

is the right count, by inclusion–exclusion for odd coverage. Enumerate the nonnegative m_J summing to m; discard any vector where two S_i are identical (no populated type distinguishes them). Its multiplicity among ordered left registers is m!/∏m_J!, so summing and dividing by K! gives the exact multiplicity for every L. Complexity for fixed K is polynomial in log n, with degree at most 2^K−1 in the number of type vectors. Carry the complete (K,L) mark through the two scalar folds: the final height is |F^K(z)−F^L(w)| with F(u)=|u−h|. This handles two tall exteriors as well as low ones. The counting construction uses the same subset indices as the [earlier dyadic Rule 90 remaining-row law](https://github.com/eliottcassidy2000/math/blob/b8a73641111bb15c12e705426fb7ed3e0f463428/research/erdos-gilbreath-open-dyadic-remaining-row-law.md), but transposes the whole boundary read rather than tracking one row.

On actual consecutive primes 94399,94421,94427,94433,94439,94441,94447,94463, the first half-gap difference row is (8 | 0,0,2,2 | 5). Here h=2, K=1, L=2, and the final height is 5. Keeping only right parity would incorrectly make no folds on the right and predict 1. This is an interior prime window, not verification of the leading wall.

## Exact replay

The code checks all joint multiplicities against direct sparse subset enumeration for 14 fixtures. At m=6,K=3, it finds 47 right counts and, for example, right count 43 is impossible. The full 64-bit plateau is never enumerated.

```js
function pc(j){let z=0;for(;j;j&=j-1)z++;return z;}
function factorial(n){let z=1n;for(let k=2;k<=n;k++)z*=BigInt(k);return z;}
function exact(m,K){
 const out=new Map(),t=2**K,v=Array(t).fill(0),d=factorial(K),F=factorial(m);
 function go(j,r){
   if(j<t-1){for(let a=0;a<=r;a++){v[j]=a;go(j+1,r-a);}return;}
   v[j]=r;
   for(let a=0;a<K;a++)for(let b=0;b<a;b++)if(!v.some((v,J)=>v&&((J>>a^J>>b)&1)))return;
   let R=0;
   for(let B=1;B<t;B++)R+=(-2)**(pc(B)-1)*2**v.reduce((sum,x,J)=>sum+((B&J)===B?x:0),0);
   const ways=F/v.reduce((p,x)=>p*factorial(x),1n);
   out.set(R,(out.get(R)||0n)+ways);
 }
 go(0,m);
 for(const [r,w] of out){if(w%d)throw Error("count");out.set(r,w/d);}return out;
}
function direct(m,K){const out=new Map(),n=2**m;
 function go(j,z,r){if(z===K){out.set(pcWord(r),(out.get(pcWord(r))||0n)+1n);return;}for(let i=j;i<n;i++){let mask=0n;for(let x=0;x<n;x++)if((x&i)===x)mask|=1n<<BigInt(x);go(i+1,z+1,r^mask);}}
 function pcWord(x){let k=0;for(;x;x&=x-1n)k++;return k;}
 go(0,0,0n);return out;
}
let checks=0;
for(let m=1;m<=5;m++)for(let K=1;K<=Math.min(3,2**m);K++){
 const a=exact(m,K),b=direct(m,K);
 if(a.size!==b.size||[...a].some(([r,w])=>b.get(r)!==w))throw Error([m,K]);checks++;
}
const A=exact(6,3);if(checks!==14||A.size!==47||A.has(43)||A.get(32)!==4726n)throw Error("fiber");
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const ps=[];for(let p=94399;p<=94463;p++)if(prime(p))ps.push(p);
const h=ps.slice(1).map((p,i)=>(p-ps[i])/2),D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
let stripe=D(h);if(stripe.join()!=="8,0,0,2,2,5")throw Error(ps);
while(stripe.length>1)stripe=D(stripe);if(stripe[0]!==5)throw Error(stripe);
```

This solves the dyadic sparse counter fiber. It does not force a sparse counter, a binary plateau, or a legal sign chamber from prime adjacency.
