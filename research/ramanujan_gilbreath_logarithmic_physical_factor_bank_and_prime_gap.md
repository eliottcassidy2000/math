# Protected rough addresses inside logarithmic genuine prime gaps

The [fixed-radius factor-bank theorem](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md) keeps a fixed admissible address mask rough at any fixed physical reach. In an infinite sequence of actual prime launches, **both** the reach and the containing prime gap can instead be at least a constant times the logarithm of the launch. This is unconditional for a fixed mask. It is not a density assertion at a growing radius.

Let A be a fixed finite nonempty set of positive half-gap addresses with {0} union 2A admissible. There is c_A>0 and an unbounded sequence of primes P such that the actual next prime exceeds P+c_A log P, and for each a in A, the composite P+2a has no prime factor at most c_A log P. In particular no other odd label at half-distance at most c_A log P can share a factor with a named label. A fixed cache of factor primes is eventually covered. This construction does not show that a fold-selected hot address is one of these named addresses.

## Reserve the mask, cover the rest, then take a prime in the class

Write K=|A|, choose H large, and plan to cover 1≤j≤B with B=floor(η_A H), with η_A small and B≥max A. For each prime ℓ≤H independently choose a uniform launch phase avoiding zero and all −2a, a∈A. Admissibility makes each choice possible. No phase chosen here can divide any named P+2a. If j is outside A, put F(j)=j times the product of (j−a) over a in A. For every odd ℓ not dividing F(j), the phase −2j is among the available choices, so the probability j survives this wheel factor is at most 1−1/ℓ. Ignore ℓ=2 since it has just one allowable phase. The probability j is still uncovered is at most
`O(1/log H) · product_(ℓ divides |F(j)|) (1−1/ℓ)^(-1)`
by the ordinary Mertens product. This bound averages to O_A(1/log H) over j≤B, j outside A. Indeed use Hölder with exponent K+1 on j and the |j−a|. The s-th moment of n/φ(n) over 1≤n≤Y is O_s(Y): expand the s-th power as a divisor sum with squarefree multiplicative coefficient f(ℓ)=(1−1/ℓ)^(-s)−1=O_s(1/ℓ), and bound the average by the convergent product of 1+f(ℓ)/ℓ. Each translated absolute argument takes any given value at most twice and stays within B+max A.

Some compatible wheel phase therefore leaves at most K+O_A(B/log H) addresses uncovered, counting the protected addresses themselves. The prime number theorem gives asymptotically H/log H primes in (H,2H]. Choose η_A≤1/4 small enough to assign every uncovered address a distinct private prime q_j in that range. At q_j set P≡−2j mod q_j, a nonzero residue since q_j>2B. At the unused primes in (H,2H] set any nonzero phase. CRT gives a reduced residue class mod the primorial through 2H. Taking the least prime P in it, [Linnik's theorem in Xylouris's treatment](https://arxiv.org/abs/0906.2749) gives log P=O(H), since the log of this modulus is O(H). As every prime up to 2H divides the modulus, P>2H. Thus each covered label is genuinely composite, not equal to its assigned prime divisor. The actual next prime is past P+2B, while the protected labels are H-rough. Since B is a positive constant times H and P→∞, both bounds hold with a fixed positive multiple of log P. The factor-sharing conclusion follows by taking the half-difference of the two odd labels.

The contrast with the [Sierpiński covering archive](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d) is that the dense wheel can cover the bulk, but a prescribed rough name needs its divisor outside the wheel. The existential large-prime bound does not imply anything on how far away the corresponding factor appears among marked *prime-launch ranks*. It also does not make the hot mask independent of the residue phases or control Gilbreath's wall.

Independent finite fixture: consecutive primes 1,468,277 and 1,468,387 have gap 110. For A={1,3}, the two named labels factor as 937·1567 and 313·4691, so both avoid the full half-distance-56 physical window. The sieve below scans to two million and finds 28 launches with the specified four-logarithm test.

```js

const M=2000000,U=new Uint32Array(M+1),p=[];
for(let n=2;n<=M;n++)if(!U[n]){
 p.push(n);for(let j=n;j<=M;j+=n)if(!U[j])U[j]=n;
}
let best,score=0,count=0;
for(let i=2;i+1<p.length;i++){
 const a=p[i],b=p[i+1],H=Math.floor(4*Math.log(a)),g=b-a;
 if(g<=Math.max(6,4*Math.log(a))||Math.min(U[a+2],U[a+6])<=H)continue;
 count++;if(g/Math.log(a)>score){score=g/Math.log(a);best=[a,b,H,U[a+2],(a+2)/U[a+2],U[a+6],(a+6)/U[a+6]];}
}
console.log({count,best,score});

```
