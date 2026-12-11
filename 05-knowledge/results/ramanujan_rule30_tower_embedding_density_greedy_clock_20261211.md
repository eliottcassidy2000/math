# The optimum embedding density between random equal-read towers is 7/10

**PROVED for independent fair addresses in the countable Hardy–Heraclitus tower family.** The towers all embed into one another and have the same finite-stage total reads, but almost surely no embedding covers more than 70% of the target in upper asymptotic density. The greedy embedding attains 70%, with a Gaussian finite-prefix fluctuation. This is an embedding between abstract towers obtained from the finite age, not a claim that their countable limits embed in the physical Rule 30 fold.

By the [classification of embeddings](https://github.com/eliottcassidy2000/math/commit/0f5bfb2707efdf09cc15766e17296e46c4f2c096), an embedding fixes the outer wrapper and is exactly an increasing subsequence match of five-vertex seed types. Each independent address bit chooses AB or BA. Let G_n be the number of target seed slots inspected by the leftmost greedy matching of the first n *pairs* of source seeds. Greedy is pointwise optimal: induction on the prefix shows that its jth match is at or before the jth match of every embedding. Thus G_n is the earliest possible target endpoint for that source prefix.

## The two-state clock

At the start of a source pair the target is either at a fresh pair boundary B or at a known leftover second letter M. Every later target pair is still fresh. The particular leftover letter need not be kept as a state: the next source first letter is independent and fair, and simultaneous letter exchange preserves all outcomes. With z counting inspected target slots, the transition matrix is

    K(z) = [ (1/2)z²+(1/4)z⁴     (1/4)z³          ]
           [ (1/2)z³+(1/8)z⁵     (1/4)z²+(1/8)z⁴ ].

From B the first pair either agrees, consuming two slots, or matches the first source letter at its second slot. The next fresh target pair then supplies the second source letter at its first or second slot with equal probability. From M, if the known leftover matches the first source letter, use it and match one remaining letter from a fresh pair. Otherwise skip it and start the same search as from B, with one extra slot used. These cases give all entries, including the possibility of leaving a known unused letter.

The stationary distribution of K(1) is (5/7,2/7), with other eigenvalue 1/8. The conditional one-pair means are 11/4 and 25/8. Starting at B yields

    E G_n = (20/7)n − (6/49)(1−8^−n),
    G_n/n → 20/7 almost surely.

For the strong law, subtract the conditional means from the bounded increments to get bounded martingale differences, then apply the finite-state ergodic theorem to the conditional means. One can alternatively use exponential concentration from the analytic moment matrix.

## Variance and inverse clock

The trace and determinant of K(z) are 3z²/4+3z⁴/8 and z⁴/8. Write λ(z) for the simple eigenvalue with λ(1)=1. The quadratic root equation yields λ′(1)=20/7 and λ″(1)=2084/343. Hence the second derivative at zero of log λ(e^s) is 264/343. The exact generating function is e_B^T K(z)^n 1; near z=1 its spectral prefactor is analytic and equals one at one, and the secondary eigenvalue is uniformly smaller in modulus. Substituting z=e^(iu/√n) in the centered characteristic function proves

    (G_n−20n/7)/√n ⇒ Normal(0,264/343).

If R(m) is the maximum number of source seed slots matched by target slot m, then R(m)=2 max{n:G_n≤m}+O(1). Inverting the last limit gives

    (R(m)−7m/10)/√m ⇒ Normal(0,33/250).

For example, to invert, the event that the number of source pairs falls below an integer k is precisely G_k>m; set k=m/(20/7)+u√m+O(1). The inverse variance for pairs is (264/343)/(20/7)³=33/1000, then multiply by four for seed slots. The almost-sure inverse law and greedy optimality prove the stated optimum over *all* embeddings for almost every pair of addresses. Since each seed has five vertices and the wrapper is finite, target vertex density is the same.

The fair-address value is not deterministic. Every addressed pair can be matched in at most two target pairs, so greedy always covers lower density at least 1/2; for constant AB source and alternating BA,AB target pairs, it uses exactly four slots for each pair, attaining 1/2. Matching identical addresses gives density one.

## Sources and replay

[November S221](../../00-navigation/S221.md) needed a retained boundary state when compressing physical tapes; the analogous boundary here is a single leftover letter, not a Hamilton-count claim. The earlier [word-template archive](https://github.com/eliottcassidy2000/math/commit/0a5d4f3e3ec25e058d9378861a035a84e05f02f8) was used by the embedding classification, but this clock studies subsequence matching of infinite addresses, not finite motif counts. For the calculation reread [Nagaev 1957, Chapter I §§2–3 and Chapter II §2](https://www2.stat.duke.edu/~scs/Projects/Stable/Laptop/Nagaev1957.pdf), especially the separation of the principal eigenvalue in the characteristic operator. Here the explicit two-state argument works from a nonstationary boundary start, with no black-box stationarity premise.

The replay exhausts 32 local word controls, checks the mean through 300 exact finite transfer steps, and checks the variance at n=300 within one unit of its leading linear term. All three use integer arithmetic.

~~~js
const K=[[[0,0,8,0,4,0],[0,0,0,4,0,0]],[[0,0,0,8,0,2],[0,0,4,0,2,0]]];
for(const M of [0,1]){
 const out=Array.from({length:2},()=>Array(6).fill(0));
 for(let mask=0;mask<16;mask++){
  let seq=M?[0]:[];
  for(let i=1;i<=3;i++){const b=mask>>i&1;seq.push(b,1-b);}
  let j=0,x=mask&1;while(seq[j++]!==x){} while(seq[j++]===x){}
  out[(j+M)%2][j]++;
 }
 if(JSON.stringify(out)!==JSON.stringify(K[M]))throw Error("transition");
}
let p=[1n,0n],m=[0n,0n],v=[0n,0n],den=1n;
for(let n=1;n<=300;n++){
 const P=[0n,0n],M=[0n,0n],V=[0n,0n];
 for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=2;k<=5;k++){
  const a=BigInt(K[i][j][k]),g=BigInt(k);
  P[j]+=a*p[i];M[j]+=a*(m[i]+g*p[i]);V[j]+=a*(v[i]+2n*g*m[i]+g*g*p[i]);
 }
 [p,m,v]=[P,M,V];den*=16n;
 const mean=m[0]+m[1], hi=8n**BigInt(n);
 if(p[0]+p[1]!==den || 49n*hi*mean!==den*((140n*BigInt(n)-6n)*hi+6n))throw Error(n);
 if(n===300){
  const variance=(v[0]+v[1])*den-mean*mean;
  const q=den**2n;
  if(343n*variance<264n*BigInt(n)*q-343n*q||343n*variance>264n*BigInt(n)*q+343n*q)throw Error("slope");
 }
}
console.log("32 word transitions and 300 exact finite means");
~~~
