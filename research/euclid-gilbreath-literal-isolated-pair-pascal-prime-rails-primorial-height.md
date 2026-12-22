# Literal isolated-pair Pascal pulses force two arithmetic prime rails

2026-12-22. This is a bridge from the [single-pulse moment model](https://github.com/eliottcassidy2000/math/blob/aad6b9a0fd9c454dc17b371ec6704d56020fabf5/research/euclid-gilbreath-or-moment-all-order-single-pulse-sharp-flat.md) to **actual integer half-gap magnitudes**, using Parmenides's comparison-sign residue register. Unlike a moment syndrome, the hypothesis below specifies the complete literal second row. No general prime-adjacency or height guarantee is inferred.

Let p_0,...,p_(N+1) be consecutive primes greater than three, N=2^k with k>=2, and g_i=(p_(i+1)-p_i)/2. Suppose
```
|g_(i+1)-g_i| = H * 1[(i & x)=x],   0<=i<N,
x congruent 2 mod 4,   H>0,   3 does not divide H.
```
Thus the literal scaled second-row mask is the Pascal image of a single pulse at x, not merely its low-degree moments. Let c=g_0 be the baseline half-gap, and sigma=sign(g_(x+1)-g_x).

## Exact integer signs from the residue states

The mask consists of isolated pairs of adjacent ones starting at 4b+2 where b contains all bits of a=x>>2. All pairs except possibly the very last have a zero immediately before and after. Let e_i indicate whether p_i and p_(i+1) have different residues in {+1,-1} modulo 3. The nonzero mask of g_(i+1)-g_i equals e_i OR e_(i+1); the assumption 3∤H identifies that mask literally. At an interior 0110 run, the three switch bits controlling the two ones must be exactly 010. Indeed the adjacent zeros force the first and last switch bits zero, and the ones force the middle bit one. The three prime residues at the first nonzero site have equal initial pair and opposite final residue; at the next nonzero site they have two equal final residues. The signed second differences are opposite modulo 3. As each is ±H and 3∤H, they are opposite as integers, not merely residues.

Thus every complete isolated pair is a single excursion of g from c to c+/-H and back. Exactly one residue switch occurs in each such pair, and no switch in between. Its signed excursion alternates from one pair to the next, since the entering prime residue sign alternates. The last pair's first excursion has the same alternating rule (zero on its left), but its terminal return is unspecified. It cannot affect the first N prime positions. In particular c is a multiple of 3 because the initial mask begins with at least two zeros, and c>H when there are at least two pulse pairs (both excursion signs then occur).

## The two rails and exact new mask

If a=N/4-1, only the terminal pair occurs; the first N labels are exactly p_i=p_0+2ci. Otherwise let t be the length of the low trailing run of ones of a. Define
```
y = 4*((a with its lowest t+1 bits cleared) OR 2^t).
```
Then for EVERY 0<=i<N,
```
p_i = p_0 + 2c i + 2 sigma H * 1[(i & y)=y].
```
Proof. The excursion gap is at index 4b+3 for an active block b, so the cumulative signed excursion switches between 0 and sigma H immediately at prime index 4b+4. For a block index b=floor(i/4), the shift is determined by the parity of active blocks strictly smaller than b. Those active blocks are precisely the supersets of a. At each permitted high block above bit t, the active positions in the low t+1 bits are 2^t-1 and 2^(t+1)-1; the cumulative parity is odd exactly for low block indices in [2^t,2^(t+1)-1]. This is the subset test for the newly set bit t, with all other earlier requirements cleared. That is exactly the marked mask y. This step would be false if the pair comparison sign were discarded or the literal H condition replaced by mod-3 equality alone.

For c>H, the shifted and baseline candidates at each internal index appear between the neighboring actual prime indices. Therefore **consecutivity** implies, for 1<=i<N-1, that the candidate on the rail selected by the mask is prime and the other is composite. This is a two-AP primality and composite fence, not simply a local predicate on residues.

## An actual primorial height bound, uniform over the marked address

The initial x zero cells give x+1 equal half-gaps c and x+2 consecutive prime sites on an arithmetic progression, so every odd prime q<=x+2 with q<p_0 divides c.

In the nonterminal case choose ANY set bit b of y. The baseline rail contains all indices with bit b zero. Such indices have the rectangular parametrization
```
i=u+2^(b+1)v,
0<=u<A=2^b,   0<=v<C=2^(k-b-1).
```
If q is an odd prime not dividing c, the images of these indices modulo q cover at least min(q,A+C-1) distinct residues. To see this, each of the two partial progressions grows its sumset by at least one for each added term until the group is full (translation by a nonzero step on the prime cyclic group has no nontrivial invariant nonempty set). Thus if q<=A+C-1 and q<p_0, these baseline prime sites would include a multiple of q, impossible. Consequently
```
product of odd q<=R, q<p_0  divides c,
R=max(x+2, max_{b set in y}(2^b+2^(k-b-1)-1)).
```
For the terminal case take R=N. In EVERY case R>=sqrt(2N)-1, by A*C=N/2. This replaces the usual period-dependent primorial argument by a rectangular all-address obstruction even when the gap pulse positions have many nonuniform separations.

In actual consecutive primes, Bertrand's postulate at p_0 gives c<p_0/2. For sufficiently large p_0 a preceding odd prime greater than p_0/2 exists (again Bertrand); hence R cannot include that prime. We can therefore remove the q<p_0 cutoff for such starts, and use the standard Chebyshev lower bound on log primorial: sqrt(N)=O(log c). Equivalently N=O((log p_0)^2) unconditionally in this **specific literal sparse-pulse family**, and N=O((log B)^2) under an actual baseline cap c<=B. If B is of Cramér size, the latter is O((log log p_0)^2). No assumption of a global prime-gap bound is made.

The rectangular divisor test is stronger than a count of the baseline labels, which need not be consecutive. A useful exact next sieve for q not dividing c: calculate the residue sets S0,S1 modulo q of indices avoiding/containing the prescribed y mask. Then the selected prime offsets, after multiplying by (2c)^(-1), give the union S0 U (S1+sigma H/c). A q covering the entire residue group is forbidden for sufficiently large p_0. The unselected indices provide the simultaneous composite fence, still to exploit.

## Scope boundary: admissible shapes of arbitrary size

For every fixed valid N,x take H=1 and c an odd primorial through N+2, bigger than H. Choose the final pair to return to c. All prime-label offsets then lie in the two rails (including the last two labels), so at every odd q<=N+2 they occupy at most two residues because q divides c; q>N+2 cannot be filled by N+2 labels. At q=2 all offsets are even. Thus this shape is wheel-admissible. Under the prime-tuple/Dickson conjecture one can make these labels consecutive primes by preassigning a distinct sufficiently large fresh prime to divide each omitted odd position via CRT, keeping all selected linear forms admissible. This is a conditional realization at arbitrarily large baselines, not an unconditional supply of primes. It is why a uniform residue-only exclusion cannot replace the height-sensitive bound.

## Actual-prime replay

Executed an Eratosthenes scan through 20,000,000, using 1,270,605 primes starting at 5. Exact h shape and literal same height H prime to3 checked at N=4,8,16,32,64,128,256. N=4 has 359 matches (all x=2), first at p_0=251 with half gaps [3,3,3,1,3], H=2. The 1,436 checked first-rail prime sites agree with the formula. There are zero matches at every tested N>=8. This finite negative test does not establish impossibility of N8 later, much less Gilbreath.

```js
function scan(limit=5000000){
const A=new Uint8Array(limit+1);A[0]=A[1]=1;for(let p=2;p*p<=limit;p++)if(!A[p])for(let j=p*p;j<=limit;j+=p)A[j]=1;
let P=[];for(let p=5;p<=limit;p+=2)if(!A[p])P.push(p);let G=P.slice(1).map((p,i)=>(p-P[i])/2),D=G.slice(1).map((v,i)=>v-G[i]),R=new Int32Array(D.length);let n=D.length;
for(let i=n-1;i>=0;i--)R[i]=D[i]?i:i===n-1?n:R[i+1];
let out=[];
for(let k=2;k<=8;k++){
 let N=1<<k,count=0,rung={},first=null,maxP=0,railCheck=0,fail=0;
 for(let i=0;i+N<=n;i++){
   let x=R[i]-i;if(x>=N||(x&3)!==2)continue;
   let H=Math.abs(D[i+x]);if(H%3===0||!H)continue;let ok=true;
   for(let j=0;j<N;j++)if(Math.abs(D[i+j])!==(((j&x)===x)?H:0)){ok=false;break}
   if(!ok)continue;count++;rung[x]=(rung[x]||0)+1;maxP=P[i];first??={P:P[i],x,H,c:G[i],gaps:G.slice(i,i+N+1)};
   let a=x>>2,b=-1,y=0;
   if(a!==N/4-1){let t=0;while(a>>t&1)t++;b=t+2;y=(a&~((1<<(t+1))-1)|1<<t)<<2}
   let sigma=Math.sign(D[i+x]),c=G[i];
   for(let j=0;j<N;j++){let expected=P[i]+2*c*j+((y&&(j&y)===y)?2*sigma*H:0);if(P[i+j]!==expected){fail++;throw Error(JSON.stringify({i,j,N,x,y,expected,actual:P[i+j]}))}railCheck++}
 }
 out.push({N,count,rung,first,maxP,railCheck,fail})
}
return {limit,nPrimes:P.length,out};
}
console.log(scan(20000000));
```

## Three recovered archive mechanisms

- [Periodic cold prime gap drift](https://github.com/eliottcassidy2000/math/commit/c7b05f3e67a5afa4101e1c8aa8d6723cc54ea5b6) uses a true repeated phase to create an AP. Here the two rails arise from comparison signs even when the sparse-pulse gaps are nonperiodic.
- [Saturated run primorial cap](https://github.com/eliottcassidy2000/math/commit/3c226481e297bb1ae7544f6c03c0dc2af81c290f) keeps a literal cap and physical return; the rectangle gives a different AP-sumset bound without periodicity.
- [Sign-free second-fold residue graph for every odd prime](https://github.com/eliottcassidy2000/math/commit/0607140df252873e74b6729cf0ec209997bfd0ff) supplies the warning that a residue mask alone does not fix the true height. Our proof uses the much stronger literal common H and its nonzero reduction modulo 3.

Next: find an analogue of the two-rail primality fence for B-2 and second-weight two-pulse repairs, where signed excursions need not alternate independently. No statement about the general Gilbreath leading wall follows yet.
