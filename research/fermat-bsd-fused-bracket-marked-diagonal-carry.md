# Chapter 15: a Frobenius carry must spend a diagonal digit

The [rank preprint's Lemma 15.7](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61306-L61355) uses a bracket and two diagonal shortenings. [The direct-block analysis](https://github.com/eliottcassidy2000/math/blob/1f7529695fee753cbfd3bd07ed33333809cff3e0/research/heraclitus-bsd-ch15-fused-kernel-certificate-one-precision-charge.md) spends one reduction cutoff, treating the binomial error of the Frobenius identity as a free q factor. The actual identity permits a finer ordinary test: **the error always carries a marked y–z diagonal factor**.

On the affine pencil chart let X,Y,Z be the pencil coordinates and let u=X−Z, v=Y−Z, f=Y^q−X, t=Z^q−Z. For prime q the integral polynomial identity is
```
t=f+u−v^q−qv H(Z,v),
H(Z,v)= Σ_{j=1}^{q−1} (binom(q,j)/q) Z^(q−j) v^(j−1).
```
Swap the pencil coordinates on the other chart; unit and sign factors do not change ideal powers. The functions u,v belong to the geometric diagonal ideals whether or not the pencil is ramified. In particular t lies in J=(f,u,v^q,qv), not just the larger (f,u,v^q,q).

## Finite staircase

In frames with bracket bound A, first diagonal thickness B, second diagonal thickness C, and precision D, let the forbidden ideal be I=(f^A)+I_xz^B+I_yz^C+(q^D). All exponents and thicknesses here are integers. For a<D put c=min(D−1−a,C−1). Then the following test suffices:
```
q^a t^b ∈ I whenever b ≥ A+B−1 + c + floor((C−1−c)/q).
```
If a≥D no restriction on b is needed. To prove this, a surviving expanded product uses at most A−1 bracket factors and B−1 first-diagonal factors. If it uses i marked qv factors and j pure v^q factors then i≤D−1−a and i+qj≤C−1. The maximum possible i+j is c+floor((C−1−c)/q) because i+floor((C−1−i)/q) is nondecreasing. The bound is sharp for the unrestricted termwise test with formal independent bracket/diagonal coordinates; an actual curve or binomial cancellation can give a further saving. Compared to the free q error bound, the saving at q exponent a is floor((C−1)/q)−floor((C−1−c)/q). This is a finite refinement, not a universal improvement to the already optimized weighted leading coefficient (which can be controlled by the c=0 term).

For q=5, A=B=1, C=11, D=4, a=0, the coarse certificate waits for power 6, the marked certificate accepts power 5. In the explicit ordinary polynomial chart at Z=1, f=u=0, t specializes to −((1+v)^5−1) in the formal test; its fourth power is nonzero modulo (625,v^11), with coefficients 500,500,250 at v^8,v^9,v^10, while the fifth power vanishes. This specialization is a replay of the marked polynomial bound, not an assertion that Z=1 and f=u=0 define an elliptic-curve family with free v.

For a whole auxiliary block, apply the staircase termwise to its (q,t) support before reduction. Away from the common special-fiber locus there is already a unit in I. In the ordinary global comparison the same three divisors and the same width-dependent Koszul argument apply; no new divisor is imposed. I checked the candidate companion rule, [(9.19) and Proposition 9.7](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex#L44588-L44622): the object to compare is the common three-map kernel on one source versus its intersection with the full-block kernel. This note changes the **ordinary input** to that comparison. It neither constructs the manuscript's mixed-family realization nor verifies reduced endpoint embeddings. The fact that the q-carry consumes a named diagonal is analogous to the marked matrix/tournament distinction: putting the carry on an unlabeled counter loses a relation even if both scalar upper bounds are recorded.

## Replay

1,080 exact modular checks against the polynomial at Z=1 and f=u=0, of which 966 hit the marked cutoff exactly. The symbolic proof above is not limited to this specialization.

```js
function replay(){
let tests=0, sharp=0; const examples=[];
function binom(n,k){let b=1;for(let j=1;j<=k;j++)b=b*(n-j+1)/j;return b;}
for(const q of [2,3,5,7])for(let D=1;D<=5;D++)for(let C=1;C<=18;C++){
const mod=q**D, base=Array.from({length:q+1},(_,i)=>i?binom(q,i):0);
let pow=[1,...Array(C-1).fill(0)];
function times(v){return v.map((_,i)=>base.reduce((s,w,j)=>j<=i?(s+w*v[i-j])%mod:s,0));}
const max=D-1+Math.floor((C-1)/q)+2, rows=[];
for(let b=0;b<=max;b++){rows.push(pow);pow=times(pow);}
for(let a=0;a<D;a++){const c=Math.min(D-1-a,C-1), b=c+Math.floor((C-1-c)/q)+1;
if(rows[b].some(x=>(x*q**a)%mod))throw Error([q,D,C,a,b]);
if(rows[b-1].some(x=>(x*q**a)%mod))sharp++;
if(q===5&&D===4&&C===11&&a===0)examples.push({b,nonzeroAt4:rows[4].map((x,i)=>[i,x]).filter(z=>z[1])});
tests++;}
}
return {tests,sharp,examples};
}
console.log(JSON.stringify(replay()));
```
