# A largest-prime splitting identity for inverse totients

This is an exact recursion for the multiplicity (A(m)) of an Euler totient value. It separates the source prime from all the primes that can feed its row, and counts their exponent **partitions**, not merely individual prime hits. As a consequence, multiplying any fixed totient by almost every prime gives a nontotient, and a positive-density explicit set of primes makes the whole positive prime-power ray empty. This explains why the [dyadic multiplicity theorem](https://github.com/eliottcassidy2000/math/commit/ae4f98179e64fa1cec1befb5679a9b22256e8c3d) has no analogue over all odd prime multipliers. It does not prove [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient) or give a collapse between two occupied fibers.

## Exact identity

Fix an odd prime p and m with all prime factors smaller than p (m=1 allowed). Define A_not_p(u) to count p-free preimages. For p-free u we have

    A_not_p(u) = A(u) − A_not_p(u/(p−1)),

where the second term is zero for a noninteger argument. Indeed any preimage of such u containing p contains it to exponent exactly one. This gives an alternating recurrence ending at a nondivisibility.

For a≥1 make the finite candidate list of primes q=1+d p^j with 1≤j≤a and d an even divisor of m. Let S run over subsets of distinct candidates, including the empty set, satisfying J=Σj≤a and M_S=∏d|m. Set u=m/M_S. Then

    A(mp^a) = Σ_S [1_{J=a} A_not_p(u) + A_not_p(u/(p−1))].        (1)

Every candidate q>p is absent from the prime factorization of mp^a and hence can occur at most once in any preimage. Removing all primes q with p|q−1 removes their exact p-contributions, whose sum is J. If p itself is absent, J=a and the remaining factor has p-free preimage of totient u. If p occurs, its exponent is necessarily 1+a−J and its predecessor divides u; remove that prime power too, leaving a p-free preimage of u/(p−1). Conversely a preimage of either residual cannot contain any selected or unselected candidate q, since its totient is p-free. Therefore restoring the factors is multiplicative and gives a distinct object for every row of the sum. There are at most v₂(m) selected labels in any one S. No asymptotic assumption on p or a is used.

When p−1 does not divide m, the retained branch is absent and A_not_p(u)=A(u) for every divisor u of m. A positive fiber at grade a is then a disjoint union of smaller full inverse-totient fibers. In particular any singleton at mp^a would force a singleton at some u≤m/2. This applies even if p≤m. As a link to the first-counterexample method, the necessity of a retained squared row in a least counterexample is classical in [Klee](https://doi.org/10.1090/S0002-9904-1947-08916-3) and [Ford's forcing discussion](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38); the new object here is the full largest-prime decomposition and its free-ray consequences.

## Uniform empty rays and thin occupied multipliers

Fix m. For each even d|m select one prime ℓ_d dividing d+1, and let L be the product of the distinct selected primes. For any p>m+1, p≡1 mod L, every 1+d p^j with j≥1 is divisible by ℓ_d and larger than it. There is no retained branch either. Hence **one arithmetic progression of primes kills A(mp^a) simultaneously for every a≥1**. A single common progression works simultaneously for any finite family of m. Among primes p it has positive natural density 1/φ(L), by the prime number theorem for progressions.

For a=1 and p>m+1, (1) becomes

    A(mp) = Σ_(even d|m) 1_{dp+1 prime} A(m/d).

In fact for any fixed exponent cap H, the number of primes p≤X with some A(mp^a)>0, 1≤a≤H, is O_(m,H)(X/(log X)²). For sufficiently large p there must be a candidate 1+d p^j with j≤H. A reducible polynomial 1+d X^j has no prime values for sufficiently large positive X. For an irreducible one, use the [Selberg upper bound for simultaneous irreducible polynomial prime values](https://arxiv.org/abs/2211.11012) on X and 1+d X^j and sum over finitely many (d,j). A fixed local obstruction only makes the upper bound easier. This statement keeps H fixed; it does not say that almost all prime multipliers kill the *entire unbounded ray*. The earlier positive-density progression does have that stronger property on its own primes.

For m=12 the first-level formula reads 4·1_(2p+1 prime)+3·1_(6p+1 prime)+2·1_(12p+1 prime), for p>13. The coefficient for d=4 is zero, since 3 is not a totient. Coinciding activation of two different terms is possible, but by the three-linear-form sieve it occurs on at most O_m(X/(log X)³) primes up to X. There is no unconditional asymptotic or infinitude assertion here for the surviving prime pairs.

## Archive inputs and limits

- [March totient telescopes](https://github.com/eliottcassidy2000/math/commit/8e1cf562ee7dc022c6e058da3f32d7ce0aeb2d06) suggested taking an exact difference after changing the integer carrier. Here the alternating recurrence removes precisely the one p-self row.
- [July level completeness and Vandermonde truncation](https://github.com/eliottcassidy2000/math/commit/9d6415f4d0234b6d4f711e6bb2f93275d4de4144) suggests a check on whether individual reachable levels fill the required aggregate. Here the actual predecessor exponents must partition a, and repeated use of the same prime is forbidden. No tournament level-completeness assertion transfers.
- [October complete aliquot inverse fibers](https://github.com/eliottcassidy2000/math/commit/80dd70de5d03a192bddedbd0f8adb779616d11db) suggested keeping omitted as well as retained fibers as distinct classes, before comparing their multiplicity. There is no inverse-aliquot or density-parameter assumption here.

The next genuinely relevant obstruction is the retained branch when p−1|m: it is not enough to know that the smaller unrestricted fibers have companions, because those companions may themselves use p. A proof could target precisely the case in which the restricted residual fiber in (1) is singleton and all the competing partition rows vanish.

## Exact replay

Direct integer totients versus (1), using the largest odd prime of each target through 50,000. Exhaustiveness: seven distinct odd primes already have product of their predecessors above 50,000. For six or fewer the ratio of an odd integer to its totient is bounded by the ratio for the first six odd primes, less than three. The factor from 2 is at most two. Thus every preimage of a target in range is below 300,000, the direct sieve bound.

~~~js

function run(){
 const M=50000,N=6*M+1,sp=new Uint32Array(N),phi=new Uint32Array(N),A=new Uint32Array(M+1);
 phi[1]=1;A[1]++;
 for(let i=2;i<N;i++)if(!sp[i])for(let j=i;j<N;j+=i)if(!sp[j])sp[j]=i;
 for(let i=2;i<N;i++){const p=sp[i],t=i/p;phi[i]=phi[t]*(t%p?p-1:p);if(phi[i]<=M)A[phi[i]]++;}
 const div=m=>{const arr=[];for(let d=1;d*d<=m;d++)if(m%d===0){arr.push(d);if(d*d!==m)arr.push(m/d);}return arr;};
 function comp(u,p){let s=0,z=1;for(;;){s+=z*A[u];if(u%(p-1))return s;u/=p-1;z=-z;}}
 const ans={targets:0,unquotiented:0,carrierOccupied:0,omittedOccupied:0,largerPrime:0,coexisting:0};
 for(let T=3;T<=M;T++){
  let p=0,u=T;while(u>1){p=sp[u];u/=p;}
  if(p===2)continue;
  let m=T,a=0;while(m%p===0){m/=p;a++;}
  const cand=[];for(let j=1,b=p;j<=a;j++,b*=p)for(const d of div(m))if(d%2===0&&sp[d*b+1]===d*b+1)cand.push([j,d]);
  let hit0=0,hit1=0;
  function walk(i,j,d){
   if(j===a)hit0+=comp(m/d,p);
   if((m/d)%(p-1)===0)hit1+=comp(m/d/(p-1),p);
   for(let k=i;k<cand.length;k++){const [e,f]=cand[k];if(j+e<=a&&m%(d*f)===0)walk(k+1,j+e,d*f);}
  }
  walk(0,0,1);
  if(hit0+hit1!==A[T])throw Error(JSON.stringify({T,p,m,a,hit0,hit1,want:A[T]}));
  ans.targets++;if(a>1)ans.unquotiented++;if(hit0)ans.omittedOccupied++;
  if(hit1)ans.carrierOccupied++;if(hit0&&hit1)ans.coexisting++;
  if(p>m+1)ans.largerPrime++;
 }
 return ans;
}

console.log(run()); // {"targets":49984,"unquotiented":1172,"carrierOccupied":797,"omittedOccupied":10453,"largerPrime":37104,"coexisting":704}
~~~
