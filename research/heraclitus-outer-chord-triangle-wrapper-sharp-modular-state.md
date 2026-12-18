# The departing square chord is an old triangle wrapper, with exact modular memory

The [outer radius-tip chord calculation](https://github.com/eliottcassidy2000/math/blob/a14b29e538ad8ae032f4e13a2599441c34cb1613/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md) gave the Hamilton count after reversing the departing square-sum matching. It is literally the [Session 197 triangle wrapper](https://github.com/eliottcassidy2000/math/blob/b65126477f87476addc619cf3850613a50b4e5ef/session197/path-polynomials/PROOF.md#4-the-cyclic-two-singleton-wrapper-is-tridiagonal). This identifies the smallest possible number of linear state coordinates modulo a prescribed integer for the full wrapper-depth sequence.

## Graph identification

At square radius R≥9 the disappearing edges are the pairs x+y=R, 2≤y<x. Reverse just these edges on the transitive tournament labelled 1,…,R. Label 1 is a universal source and R−1,R are universal sinks in order, so removing them preserves the Hamilton count. Among the remaining labels, each outer pair a,b has a→(every interior vertex)→b→a. Removing a,b leaves the same rule. Therefore the graph is obtained by repeatedly applying W(X)=C₃[X,K₁,K₁]. At even R the core is a singleton with (R−4)/2 wraps, and at odd R the core is a transitive pair with (R−5)/2 wraps. This is a single seam, not a two-seam or whole-cap model.

## Exact modular state budget

Set e=0 for the singleton core and e=1 for the transitive pair. The archived central-factorial transfer is a tridiagonal matrix A: the upward step has weight one, the level weight at height k is k²+6k+3+2e, and the downward weight from j is b_j=2j(j+e)(2j+1). Start at height zero and read height zero. In particular the integer sequence is h_t=e₀ᵀAᵗe₀. Put B₀=1 and
```
B_d = ∏_(j=1)^d b_j = (d+e)!(2d+1)!.
```
For any M≥2, the **minimum dimension among fixed linear updates and linear reads over Z/M** for the entire sequence h_t is the least d≥1 such that M divides B_d.

For the upper bound, any closed walk that reaches height d pays B_d on its way back to height zero, so delete height d and above. Truncating instead to d−1 states first loses a walk at time 2(d−1), where its weight B_(d−1) is not zero modulo M.

For minimality among all realizations, use the monic Jacobi polynomials P_i with P₀=1, P₁=x−a₀, P_(i+1)=(x−a_i)P_i−b_iP_(i−1). Direct induction gives P_i(A)e₀=e_i and e₀ᵀP_i(A)=B_i e_iᵀ. The two unit triangular polynomial transforms of any leading N×N Hankel matrix thus give diag(B₀,…,B_(N−1)). This is the standard orthogonal-polynomial Smith mechanism of [Miller–Stanton](https://arxiv.org/abs/1704.03539). Choose p^a∣M for which B_(d−1)≠0 modulo p^a. Over Z/p^a the leading d×d diagonal image needs d generators, since each nonzero cyclic summand contributes one modulo p times that image. An r-coordinate linear realization factors the Hankel image through a submodule of (Z/p^a)^r, which requires at most r generators by lifting to a sublattice of Z^r. Hence r≥d.

## 144 and 1,440

| Modulus | Singleton core | Transitive-pair core |
|---:|---:|---:|
| 144 | 3 | 2 |
| 1,440 | 3 | 3 |

At the actual square radius R=144 there are 70 wraps on the singleton core, and the Hamilton count is **831 modulo 1,440**, hence 111 modulo 144. Radius 1,440 is not itself a square seam; here it is a precision budget. For odd prime p both cores need (p−1)/2 states. For prime powers the exact width follows by computing the two factorial valuations.

The lower bound is for the full depth sequence, not for computing only square-radius depths or for nonlinear encodings. It gives neither a Gauss discrepancy estimate nor new Chan–Pak spectrum coverage.

```js
function width(M,e){
 let B=1n;
 for(let d=1;;d++){B=B*BigInt(2*d*(d+e)*(2*d+1))%M;if(!B)return d;}
}
function stream(M,e,d,T){
 let u=Array(d).fill(0n), out=[];u[0]=1n;
 for(let t=0;t<=T;t++){
   out.push(u[0]);
   u=u.map((x,k)=>((u[k-1]??0n)+BigInt(k*k+6*k+3+2*e)*x+
                  BigInt(2*(k+1)*(k+1+e)*(2*k+3))*(u[k+1]??0n))%M);
 }
 return out;
}
for(const p of [2n,3n,5n,7n,11n,19n])for(let a=1n;a<=6n;a++)for(const e of [0,1]){
 const M=p**a,d=width(M,e),s=stream(M,e,d,180),r=stream(M,e,181,180);
 if(s.some((v,i)=>v!==r[i]))throw Error([String(M),e,d]);
 if(d>1&&stream(M,e,d-1,180).findIndex((v,i)=>v!==s[i])!==2*(d-1))throw Error("first loss");
}
if(width(144n,0)!==3||width(144n,1)!==2||width(1440n,0)!==3||width(1440n,1)!==3||
   stream(1440n,0,3,70)[70]!==831n)throw Error("rung");

```
