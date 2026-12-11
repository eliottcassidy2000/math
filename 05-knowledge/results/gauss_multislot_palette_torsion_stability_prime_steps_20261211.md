# When adding sheets creates torsion: exact palette stability and prime-step maps

The [multi-slot weighted inclusion](gauss_all_width_cyclic_palette_diagonal_transport_20261211.md) decomposes into Gaussian-binomial blocks; [Neményi](https://github.com/eliottcassidy2000/math/blob/991d463a80e0fc7b4ebaec0cade48d59d1d4eefe/05-knowledge/results/weighted_palette_multislot_gaussian_blocks_smith_and_transport_20261211.md) independently computes their Smith groups by packet recursion and gives polynomial reduction and transfer. The closed chain formula below is the cyclotomic circulant specialization of [Noferini–Williams](https://arxiv.org/abs/2610.19205), with a direct proof for squarefree blocks. [Kaczynski’s concurrent palette derivation](https://github.com/eliottcassidy2000/math/blob/ec74c3e347251d04af20c8c2a7075c517f7c303a/05-knowledge/results/kaczynski_quantum_palette_higher_inclusion_full_smith_prime_towers_20261211.md) gives the same prime-tower list. The new outputs here are the least torsion-free period, the exact criterion for *all its multiples* to remain free, and the prime-step normal forms on the actual torsion maps.

## Exact chain read

For one block let S be the set of indices of its cyclotomic factors. It is squarefree, and for a Gaussian binomial \({a\brack b}_q\) its membership bit at d is \(\lfloor a/d\rfloor-\lfloor b/d\rfloor-\lfloor(a-b)/d\rfloor\). Use the scalar quotient by P=product of \(\Phi_d\) over S and q^m−1. For a prime p write m=p^h w, \(p\nmid w\). For each u|w form the chain \(E_u=\{e\ge0:up^e\in S\}\). Put
\[
 a_u=\#\{e\in E_u:e>h\},\qquad
 b_u=\sum_{0\le e\le h,\ e\notin E_u}\varphi(p^e).
\]
This contributes exactly \(\varphi(u)b_u\) factors of order \(p^{a_u}\) (omit order one); the integral free rank is \(\sum_{d\in S,d\mid m}\varphi(d)\). Take the direct sum across all scalar blocks and their ballot multiplicities.

For the direct proof let D be the common monic factors, P=DA and q^m−1=DB. Multiplication by D identifies finite torsion with Z[q]/(A,B), since the quotient by its image is the free abelian ring Z[q]/D. Work p-adically after adjoining the w-th roots in an unramified extension O; this does not change elementary exponents. The factors at distinct residue roots are comaximal. At a fixed residue root ζ of order u take x=q/ζ. Write \(f_e(x)=\Phi_{p^e}(x)\), including \(f_0=x-1\). In this component B is, up to units, \(B_h(x)=\prod_{e\le h,e\notin E_u}f_e(x)\), so \(x^{p^h}=1\) there. In A, each retained factor whose conductor has p-free part u becomes \(f_e(x)\) up to a unit, and all the others are units. Each such retained e is >h, so \(f_e(x)=p\) in \(O[x]/B_h\), *exactly*, by the geometric sum. Thus the local torsion block has model \(O[x]/(B_h,p^{a_u})\), with an O-basis of length b_u before reducing by \(p^{a_u}\). There are \(\varphi(u)\) choices of ζ. No ramified character splitting is used.

## Prime-step maps on the marked finite part

Keep w fixed and pass from p^h w to p^(h+1) w. In a fixed ζ-chart choose the free-cut polynomial for torsion to be the product of the selected \(f_e\)'s among 0,…,h. This is an allowed local rescaling by a unit. Write f for \(f_{h+1}\).

* If \(h+1\in E_u\), the residual polynomial B_h is unchanged and a_u decreases by one. Reduction from the new to the old torsion block is multiplication by p; transfer from old to new is reduction modulo \(p^{a_u-1}\).
* If \(h+1\notin E_u\), the exponent is unchanged and B_h grows to \(fB_h\). Reduction is the natural polynomial quotient; transfer is multiplication by f, an injection with cokernel free of rank deg f over \(O/p^{a_u}\).

Indeed the period transfer polynomial is \(\Phi_{p^{h+1}}(x^w)=f(x)U(x)\). Every root of f is a root of the numerator since \(p\nmid w\), so U is a polynomial. In \(O[x]/B_h\), both numerator and f evaluate to p and the lattice is p-torsion free, hence \(U=1\) there. This gives the two exact maps after canceling the free-cut factors. In both cases their composite is p, with different information losses: growing a selected stage lowers existing orders, while growing an unselected stage can add new same-order directions. New residue sectors also become available when the prime-to-p part changes.

## A finite saturation algorithm, and a counterexample to monotone freedom

A failed chain at m has \(a_u,b_u>0\). For any multiple M of m that is torsion-free, the previously unselected lower level persists and the residue sector u remains present. Therefore \(v_p(M)\) must reach \(\max E_u\). Start at m=1 and raise each failed p-exponent to \(\max E_u\); repeat over all scalar blocks if there are several. Each forced step divides every torsion-free candidate and stays within lcm(S) (or the lcm of all supports). It terminates at the least torsion-free palette in divisibility order and hence also in size.

A different question is whether *every* multiple of a given m will be torsion-free. In each p-chain, put \(H=\max E_u\). If there is a missing level e<H, even a sector u not presently available can be exposed at a larger multiple, unless \(v_p(m)\ge H\). Indeed one can multiply the prime-to-p part by enough to expose u, and raise the p-valuation to exactly \(\max(v_p(m),e)<H\). Conversely, if every such chain has \(v_p(m)\ge H\), no multiple can fail: a chain with no lower gap never gives torsion. The least permanently safe palette thus takes, for each p, the maximum H over all chains with a lower missing stage.

The block \({7\brack3}_q=\Phi_5\Phi_6\Phi_7\) is a small separation. Its least torsion-free period is **35**. At period **70**, the missing degree-one \(\Phi_2\) component meets \(\Phi_6\) on the 3-chain, creating \(C_3\) without changing the free rank 10. At 105 the analogous torsion is \(C_2\). At 210 all torsion disappears, and **210** is the least permanently safe period. In fact the torsion-free periods for this block are exactly the multiples of 35 which are divisible by both 2 and 3 or by neither.

## Direct modular checks

The script generates Gaussian-binomial coefficients by their recurrence in the cyclic group ring, independent of the conductor decomposition, and compares local pivot histograms at 2, 3, 5 and 7 through depth five. There are 11,040 comparisons; the supplementary nonmonotonic search finds the 35→70 example.

~~~js
function hist(A,p,h){
 A=A.map(r=>r.slice());let n=A.length,q=p**h,at=0,H=[];
 for(let e=0;e<h;e++){
  let start=at;
  while(at<n){
   let i=at,j=at,found=false;
   for(i=at;i<n&&!found;i++)for(j=at;j<n;j++)if(A[i][j]%p){found=true;break}
   if(!found)break;i--;[A[i],A[at]]=[A[at],A[i]];
   if(j!==at)for(let a=at;a<n;a++)[A[a][j],A[a][at]]=[A[a][at],A[a][j]];
   let inv=1;while(inv*A[at][at]%q!==1)inv++;
   for(let a=at+1;a<n;a++)if(A[a][at]){
    let c=A[a][at]*inv%q;
    for(let b=at+1;b<n;b++)A[a][b]=(A[a][b]-c*A[at][b]+q*q)%q;
    A[a][at]=0;
   }at++;
  }
  H.push(at-start);q/=p;
  for(let a=at;a<n;a++)for(let b=at;b<n;b++)A[a][b]/=p;
 }return H.join()
}

const divisors=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const phi=n=>Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1).length;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function carry(a,b){return new Set(Array.from({length:a},(_,i)=>i+1).filter(d=>Math.floor(a/d)>Math.floor(b/d)+Math.floor((a-b)/d)))}
function predict(S,m,p,h){
 let l=m,H=0;while(l%p===0){l/=p;H++}
 let out=Array(h).fill(0);
 for(let u of divisors(l)){
   let a=0,rank=0;
   for(let d of S)if(d%u===0){let z=d/u,e=0;while(z%p===0){z/=p;e++}if(z===1&&e>H)a++}
   for(let e=0;e<=H;e++)if(!S.has(u*p**e))rank+=phi(u*p**e);
   if(a<h)out[a]+=rank;
 }return out.join();
}
function rows(a,b,m,q){
 let P=Array.from({length:b+1},()=>Array(m).fill(0));P[0][0]=1;
 for(let n=1;n<=a;n++) for(let j=Math.min(n,b);j>=1;j--)
 for(let x=0;x<m;x++)P[j][(x+n-j)%m]=(P[j][(x+n-j)%m]+P[j-1][x])%q;
 return Array.from({length:m},(_,i)=>Int32Array.from({length:m},(_,j)=>P[b][(m+i-j)%m]));
}
let tests=0;
for(let a=1;a<=20;a++)for(let b=0;b<=a;b++)for(let m=1;m<=12;m++)for(let p of [2,3,5,7]){
 const actual=hist(rows(a,b,m,p**5),p,5),S=carry(a,b),expected=predict(S,m,p,5);
 if(actual!==expected)throw Error([a,b,m,p,actual,expected]);tests++;
}
const primes=[2,3,5,7,11,13,17,19,23,29,31];
const clean=(S,m)=>primes.every(p=>predict(S,m,p,1)===String(m-[...S].filter(d=>m%d===0).reduce((n,d)=>n+phi(d),0)));
for(let a=3,done=false;a<=25&&!done;a++)for(let b=1;b<a&&!done;b++){
 let S=carry(a,b);
 for(let m=1;m<=120&&!done;m++)if(clean(S,m))for(let p of primes.slice(0,5))if(!clean(S,m*p)){console.log({a,b,m,p,S:[...S]});done=true;break}
}
console.log({tests});
~~~
