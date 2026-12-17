# Lonely Runner: exact CRT cut rank and the carry in a recursive cover certificate

This answers the two arithmetic-tensor and recursion questions on a finite marked grid. The [mod-496 rank-16 obstruction](https://github.com/eliottcassidy2000/math/blob/749ba8bca82e33e0cb41830e0e8e7c3c8ae263cd/research/lonely-runner-kleene-crt-tensor-certificate-and-rank-obstruction.md) is the smallest relevant case of an exact lattice formula. At doubling, the missing datum is an explicit carry bit, not a generic appeal to self-reference.

## Exact separable rank on a CRT cut

Use threshold 1/N with N>=2, L=Nq, and a prime p>L. Split speed and time numerators modulo pL. For product residue z, put x=L^−1 z mod p and y=p^−1 z mod L; then z/(pL) equals x/p+y/L modulo one. Define the arithmetic matrix
```
S(x,y) = 1[ ||x/p+y/L|| < 1/N ].
```
Across the cut (speed mod p,time mod p) | (speed mod L,time mod L), the integer bad-time mask is exactly the pullback of S by the two local multiplication maps. Every x and y occurs, e.g. by using one local multiplier 1. Thus duplicating rows and columns gives the full arithmetic flattening, with the same nonzero Smith factors. This is a concrete finite contraction in the spirit of the [arithmetic tensor geometry release](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md); it does not use its asymptotic-spectrum results.

For x != 0, the row is the cyclic interval of 2q entries beginning at y=−q−floor(Lx/p). Since p>L, these starts give every residue. Adjacent shifts differ by e_(j+2q)−e_j. For F=gcd(2q,L), these differences generate the kernel of taking the F coordinate sums by residue modulo F. The interval maps to the constant vector with entry 2q/F on the F classes. Hence the nonzero-x rows have rank L−F+1, and their lattice has all unit Smith factors except the last nonzero factor 2q/F. This lattice statement follows by choosing one representative unit vector in each residue class and integer differences to it.

The x=0 row is the interval of 2q−1 entries with the strict endpoint missing. Its residue-sum vector is h*1−e_i, with h=2q/F. For F>=2, the two residue-sum vectors generate a rank-two lattice of index h in their saturation (their 2-by-2 minors have gcd h). Thus the full rank is L−F+2 and again the only potentially nonunit Smith factor is h. If F=1, adjoining the exceptional row adds no rank but changes the last factor to 1, since the two interval lengths are coprime. For the dyadic case N even, F=2q and h=1; **all nonzero Smith factors are units**, so the ranks hold in every characteristic. In particular (p,L,N)=(31,16,16) gives rank 15 on nonzero p-products and rank 16 on the full grid. These are exact arithmetic separable ranks across this specific cut, not Boolean rectangle-cover ranks.

## The carry that a doubling recursion has to keep

For a coarse time t, let vt=m+x, with m integral and 0<=x<1. The children are (t+i)/2 for i=0,1. For even v, both bad bits equal the old radius-ρ bit of v/2 at t. For odd v, child i is bad exactly when
```
(x<2ρ and m+i is even) or (1−x<2ρ and m+i is odd).
```
This follows by reducing (m+x+iv)/2 modulo one. At ρ<=1/4 an odd speed can hit at most one child. The coarse radius-2ρ bad bit retains whether there is a hit but not **which child** it covers. For a block of speeds, both children are covered iff a common even-speed hit exists or there is an odd hit on each of the two named children. For example at t=1/17 and ρ=1/16, {1,33} cover only the first child, whereas {1,19} cover both. In both cases both odd speeds have a bad coarse radius-2ρ bit.

A recursive verifier on depth h evaluates its two children with depth h−1 and ANDs their cover results, eventually evaluating the exact multiplication mask at h=0. [Kleene's recursion theorem](https://www.cambridge.org/core/journals/journal-of-symbolic-logic/article/abs/on-notation-for-ordinal-numbers/8E7DD0884850CD48531D480762321541) can produce an evaluator that calls its own index, but is not a termination argument. Explicitly, if F maps a proposed subroutine index to the code for this wrapper, form partial procedure H(x,y)=φ_(F(s(x,x)))(y), with s the parameterization map. For a two-argument index j of H, e=s(j,j) has φ_e=φ_(F(e)). The actual finite verification comes from the decreasing h and correct marked arithmetic at the leaves. No bound on the required h for arbitrary speed data follows from this self-index. A concrete warning is the tight progression 1,...,N−1: on any odd-denominator time grid it covers every time at strict bad radius 1/N, yet there is a lonely time at 1/N when N is even. Indeed the pigeonhole bound on N circle points gives <=1/N, and an odd denominator cannot give equality for any runner. Persistence on an odd-denominator refinement tree is not a counterexample.

The [registered tournament seam](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) suggests keeping a common index, the [base-five carry tensor](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/base5_phase_cut_fractal_and_tensor_carry_20261209.md) separates a phase mark from a scalar grade, and the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) warns against dropping integral information. The same distinction occurs on actual primes already at the first Gilbreath fold: the consecutive packets (103,107,109) and (109,113,127) have half-gap pairs (2,1) and (2,7), identical mod 6; their next cells are 1 and 5, different mod 3. The integer order mark matters even when residues on both inputs are known. None of these finite comparisons closes the p=31 gate or the unbounded Lonely Runner conjecture.

## Exact even-N checks

```js

function audit(p,L,N){
 const q=p*L,t=L/N;
 const bad=(x,m,n)=>{x=((x%m)+m)%m;return n*Math.min(x,m-x)<m;};
 function gcd(a,b){return b?gcd(b,a%b):a;}
 function rk(A,mod){let r=0,h=A.map(x=>x.slice());for(let j=0;j<L;j++){
 let k=h.findIndex((x,i)=>i>=r&&x[j]);if(k<0)continue;
 [h[k],h[r]]=[h[r],h[k]];let a=1;while(a*h[r][j]%mod!==1)a++;
 for(let v=j;v<L;v++)h[r][v]=h[r][v]*a%mod;
 for(let i=r+1;i<h.length;i++){let c=h[i][j];for(let v=j;v<L;v++)h[i][v]=(h[i][v]+mod*mod-c*h[r][v])%mod;}
 r++;}return r;}
 const S=Array.from({length:p},(_,x)=>Array.from({length:L},(_,y)=>+bad(L*x+p*y,q,N)));
 for(let x=1;x<p;x++)if(S[x].reduce((a,b)=>a+b,0)!==2*t)throw Error('row');
 for(let r of [2,3,5,37]) if(rk(S,r)!==L-2*t+2||rk(S.slice(1),r)!==L-2*t+1)throw Error('rank');
 let checks=0;
 for(let d=2;d<=24;d++)for(let j=0;j<d;j++)for(let v=1;v<=100;v++){
  const m=Math.floor(v*j/d),x=v*j-m*d;
  for(let i=0;i<2;i++){
   let z;
   if(v%2===0)z=bad(v/2*j,d,N);
   else z=(N*x<2*d&&(m+i)%2===0)||(N*(d-x)<2*d&&(m+i)%2===1);
   if(z!==bad(v*(j+i*d),2*d,N))throw Error('carry');++checks;
  }
 }
 return [p,L,N,L-2*t+1,L-2*t+2,checks];
}
for(const a of [[31,16,16],[37,32,16],[67,64,16],[13,8,4],[17,16,2]])console.log(audit(...a));
```
