# A marked tournament frame for elliptic traces, and the BSD ledger it can feed

The [December 19 BSD preprint](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026) claims equality of rational and analytic ranks over Q, not the general leading-coefficient formula. Its Chapter 3 finite-field counting corollary uses the **signed Frobenius traces at prime powers**, not just point-count parity. A Paley tournament supplies these local data for split cubics; a simple extension handles every odd good prime. Neither construction is a proof of the preprint's local-to-global step.

## The pair-root trace vectors are an exact tight frame

Let q be a finite field order congruent to 3 mod 4, χ its quadratic character extended by zero, and S[x,a]=χ(x−a), the sign of the named arrow from a to x. For an unordered pair e={a,b}, let v_e(x)=S[x,a]S[x,b] and u_e=Sᵀv_e. At c distinct from a,b, u_e(c) is the negative Frobenius trace of y²=(x−a)(x−b)(x−c), by counting the two square roots or the one root at zero and adding the point at infinity. At c=a,b the values are signed unit corrections: u_e(a)=−χ(b−a), u_e(b)=−χ(a−b). Include these when comparing rows. For instance p=7 and roots (0,1,3) give trace 4 and four points.

Let U have columns u_e, including the seam coordinates. Then the exact frame is

    U Uᵀ = [(q²−2q−1)/2](qI−J),
    ||u_e||² = q²−2q−1.

Indeed the analogous matrix V with columns v_e satisfies (VVᵀ)_(x,x)=binom(q−1,2). For distinct x,y put z_a=S[x,a]S[y,a]. Its sum is −1 and its squared sum q−2, by the doubly regular identities, so Σ_(a<b) z_a z_b = (3−q)/2. The coefficient of I in VVᵀ is (q²−2q−1)/2. Apply Sᵀ and S, using SᵀS=qI−J and S summing to zero. The norm follows from ||v_e||²=q−2 and Σv_e=−1. Thus pairing against the local trace bank and resynthesizing recovers every centered field-indexed vector with exactly one uniform gain. The frame calculation uses only the doubly regular tournament identities, not the Paley arithmetic. Its trace interpretation does use the field.

As Lagrange independently observed in the channel, for disjoint pairs e,f the trace-vector inner product reads the **quartic** Frobenius trace. More explicitly

    u_e·u_f = q(v_e·v_f)−1 = −q(a_q(C)+1)−1,
    C: y²=∏_(r∈e∪f)(x−r).

The extra +1 is from the two rational points at infinity of the monic quartic. Thus the cubic local data and quartic overlap comprise the two sides of the same frame. The archive already has the [quartic cut readout](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/hadamard_paley_four_cut_elliptic_trace_and_doubled_separation_20261212.md), the [norm-cubic marked line](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/tournament_dictionary_paley_subfield_elliptic_trace_20261211.md), and an [independent four-port tight frame](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/hadamard_doubly_regular_tight_frame_four_port_decoder_20261212.md). Here the frame vectors themselves are cubic trace profiles, not four-port probes of an unknown skew matrix.

## Exact scope of the link to rank

At any odd good prime p, write the reduction as y²=f(x) with monic squarefree cubic f. Take a root r from each irreducible factor of degree d. Its factor is Norm(x−r), so the quadratic sign of the factor at x∈F_p equals χ_(p^d)(x−r). Read these signs from each corresponding field board and multiply over the factors, counting zeros separately. For p^d≡3 mod 4 this is the usual Paley tournament. For p^d≡1 mod 4 use the symmetric Paley sign table as cross orientations between two named copies, with matched entries marked zero and internal arcs arbitrary. This last board is a marked tournament encoding, not a canonical Paley tournament on one copy.

The resulting sum is −a_p. If α_p+β_p=a_p and α_pβ_p=p, the preprint uses A(p^j)=α_p^j+β_p^j, computed by A_0=2, A_1=a_p, A_j=a_p A_(j−1)−p A_(j−2). For the p=7 example A(49)=2; it is **not** the squared-prime Dirichlet coefficient a_p²−p. Substituting the marked counts and their prime-power recurrences in the preprint's Chapter 3 weighted counting identity supplies the entire odd-good-prime contribution. Finitely many omitted local factors are nonzero at the center and only affect the lower-order terms there; the global analytic argument is essential for reading rank from the quadratic term. A finite bank, unlabeled tournament types, or only the split Paley primes is not such an argument.

## Replay: four small Paley orders

```js
for(const p of [7,11,19,23]){
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p)),chi=x=>{x=(x%p+p)%p;return !x?0:sq.has(x)?1:-1;};
 const S=Array.from({length:p},(_,x)=>Array.from({length:p},(_,a)=>chi(x-a))),pairs=[];
 for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)pairs.push([a,b]);
 const U=pairs.map(([a,b])=>Array.from({length:p},(_,c)=>S.reduce((n,x)=>n+x[a]*x[b]*x[c],0)));
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),C=(p*p-2*p-1)/2;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){if(U.reduce((s,a)=>s+a[x]*a[y],0)!==C*(x===y?p-1:-1))throw Error("frame");}
 let n=0;
 for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
   const A=[...pairs[i],...pairs[j]];if(new Set(A).size!==4)continue;
   const f=x=>A.reduce((v,a)=>(v*(x-a))%p,1);let count=2;
   for(let x=0;x<p;x++)for(let y=0;y<p;y++)count+=+(chi(y*y-f(x))===0);
   const ap=p+1-count;
   if(dot(U[i],U[j])!==-p*(ap+1)-1)throw Error("quartic");n++;
 }
 const ap=-(U[pairs.findIndex(x=>x[0]===0&&x[1]===1)][3]);
 console.log({p,quarticChecks:n,splitCubicTrace:ap});
}
```
