# Wang doubling: fixed-budget projective mark counts

**Proved reduction.** The seminar's [exact-budget residue clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796884244686389)
suggests conditioning on the exact marked set, rather than varying its
weight uniformly. For Paley II, the full projective group (including
the nonsquare-determinant coset) preserves every exact marked coefficient.
It gives a pointed slope formula and reduces the four-terminal layer
of [the squarefree reduction](SQUAREFREE-TERMINALS.md) to a cross-ratio sum.

## Signed projective invariance

Let X=P¹(F_q), q≡1 mod 4, n=q+1, and choose nonzero representatives
v_i. Put C_ij=χ(det(v_i,v_j)) with χ(0)=0. Define the multivariate
polynomial

    P(t_i:i∈X) = per(C⊗A + diag(t_i)⊗K)

with the previous A and K. Write c(S) for the coefficient of the product
of t_i over i∈S. Paired cancellation of two marks at one vertex gives
multiaffineness by the same local per(K)=0 argument as before. Simultaneously
swapping row bits and negating the second column bit in every pair sends
all t_i to −t_i with permanent multiplier (-1)^n=1. Consequently
c(S)=0 for odd |S|.

For g∈GL₂(F_q), write g v_i = λ_i v_(g i).
The transported conference entries differ by signs χ(λ_i)χ(λ_j)
at their endpoints and the common scalar sign χ(det g).
Endpoint signs conjugate the doubled matrix and leave the permanent
unchanged; the marked blocks are unchanged because their endpoint signs
square to one. The common sign changes every coefficient with |S| marks
by χ(det g)^(2n−|S|), which is one for even |S|; the odd coefficients
are already zero. Thus c(g S)=c(S) for all projective g, not just the
square-determinant subgroup.

## Exact consequences

Let F(t)=P(t,...,t). For 1≤r≤3 let D_r(t) be the partial derivative
of P once in each of any r distinct t_i, followed by specialization
to t. Since PGL₂ is sharply triply transitive, D_r does not depend on
that choice. Multiaffineness and the chain rule give

    F^(r)(t) = n(n−1)···(n−r+1) D_r(t).

In particular when n=2ℓ^e, the first normalized derivative is exactly
F'(1)/ℓ^e=2D₁(1), a two-row-block pointed permanent sum. This removes the
group-size division *before* modular computation. It does not by itself
give an efficient evaluation of that pointed minor.

Write J(U)=c(X∖U), where U is the unmarked terminal set. The degree n−2
coefficient is binom(n,2) times the contribution of the single terminal
pair {∞,0}. For the degree n−4 coefficient,

    [t^(n−4)] F(t) = q(q²−1)/24 · Σ_{λ∈F_q∖{0,1}} J({∞,0,1,λ}).

An ordered quadruple is identified by its cross-ratio and an ordered
triple. For every λ there are |PGL₂|=q(q²−1) ordered quadruples; each
unordered quadruple occurs 24 times in the combined sum. The six
anharmonic images of λ simply group equal terms. Exceptional smaller
anharmonic orbits must be counted by their *actual* number of distinct
parameters, not automatically by six. This reduces the number of
potential four-terminal representatives from order q⁴ to order q,
independently of the cost of a single terminal calculation.

## Direct exact control: q=5

Evaluate all 64 Boolean marked specializations by exact subset permanent
and use ordinary Boolean Möbius inversion to recover c(S). The resulting
F(t) is 5120−61440t²+15360t⁴−5120t⁶ in the displayed gauge. Every subset
of the same size has the same coefficient in this small field. In
particular each four-terminal coefficient is −4096; all three cross-ratio
parameters give that value and the factor 120/24 gives the correct total.
The integer value F(1)=−46080 agrees with the previous control.

```js
const replay = ()=>{
const A=[[1,1],[1,-1]],K=[[1,-1],[-1,-1]];
const q=5,n=q+1,N=2*n;
const V=Array.from({length:q},(_,i)=>[1,i]).concat([[0,1]]);
const sq=new Set([1,4]);
const C=V.map(([a,b])=>V.map(([c,d])=>{const t=((a*d-b*c)%q+q)%q;return t===0?0:sq.has(t)?1:-1;}));
function value(mask){
const D=Array(1<<N).fill(0n);D[0]=1n;const p=new Uint8Array(1<<N);
for(let s=1;s<D.length;s++){p[s]=p[s>>1]+(s&1);let i=p[s]-1,u=s;while(u){const b=u&-u,j=31-Math.clz32(b),x=i>>1,y=j>>1;const w=C[x][y]*A[i&1][j&1]+((x===y&&(mask>>x&1))?K[i&1][j&1]:0);if(w)D[s]+=BigInt(w)*D[s^b];u^=b;}}
return D.at(-1);
}
const d=Array.from({length:1<<n},(_,s)=>value(s));
for(let i=0;i<n;i++)for(let s=0;s<d.length;s++)if(s>>i&1)d[s]-=d[s^(1<<i)];
const sums=Array(n+1).fill(0n),counts=Array.from({length:n+1},()=>new Map());
for(let s=0;s<d.length;s++){const k=s.toString(2).replaceAll("0","").length;sums[k]+=d[s];const key=String(d[s]);counts[k].set(key,(counts[k].get(key)||0)+1);}
const res=sums.map(String);if(res.join()!=="5120,0,-61440,0,15360,0,-5120"|| counts.some(m=>m.size!==1))throw Error("q=5 replay");return {res,counts:counts.map(x=>[...x])};
};
console.log(JSON.stringify(replay()));
```
