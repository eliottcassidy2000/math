# Exact quotient-probe cost at every promised obstruction dimension

This closes the gap between [the projective dimension-promise bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796906476448929) and [Lagrange’s extension-field lower bound and exact line case](https://github.com/eliottcassidy2000/math/commit/61d3c2fa), in the finite readout of [Gauss’s arithmetic obstruction lattice](https://github.com/eliottcassidy2000/math/commit/774ba69db0c4eed72946f657dc303f69a263613a).

Let D have dimension m over F_q and let the hidden W have known dimension d, 1≤d<m. A deterministic adaptive probe chooses a quotient and learns whether its kernel contains W, equivalently a yes/no containment question for W. Allow even arbitrary ambient subspace queries. The exact worst-case number is

    ((m−d)(q−1)+1) · (q^d−1)/(q−1).

Point-membership probes in the annihilator suffice. This is a query complexity theorem about the arithmetic-source readout, not about survival on Habiro.

## Upper bound by building both halves of a basis

Dualize: the unknown U=W-perp is an r-dimensional subspace, r=m−d, and an allowed point probe asks whether a projective direction belongs to U. Maintain independent bases A⊂U and B with span(B)∩U=0; together they span the input basis vectors already processed. For the next coordinate vector x, ask whether x−b lies in U for each b∈span(B), stopping on the first yes. The queried vectors are nonzero because x is outside the processed span, and at most one b works.

If one works, append x−b to A. Otherwise append x to B; its enlarged span still misses U because no nonzero multiple of x can differ from a vector of the old B by a vector of U. If B already has d members, the decomposition is onto and the final choice of b is inferred after q^d−1 misses. A B-expansion with current size i costs exactly q^i, for i=0,…,d−1, totaling (q^d−1)/(q−1). Each of the r A-expansions costs at most q^d−1: before full B, at most q^(d−1)≤q^d−1, and afterward the final candidate is inferred. This attains the claimed bound.

## Matching lower bound: a separate affine blocker for each transverse direction

In dual form a general query specifies S and asks S⊂U. Answer no whenever possible, and yes only when forced. The forced yes replies never remove candidates. At termination the negative queries alone distinguish the survivor U₀ from every other r-space. From each negative query take one projective point in S outside U₀. Every target excluded by this query contains the selected point. Thus the selected projective points outside U₀ must hit every other r-space.

Partition these points by their projective image in V/U₀. There are E=(q^d−1)/(q−1) possible directions. For each, its preimage together with U₀ is an (r+1)-dimensional vector space. The r-dimensional subspaces in this slab other than U₀ are all its projective hyperplanes other than infinity. Their affine parts are all affine hyperplanes of AG(r,q). A point in another slab cannot hit one of them. The [Jamison–Brouwer–Schrijver blocking bound](https://ir.cwi.nl/pub/9858/9858D.pdf#page=1) thus forces r(q−1)+1 probes separately in **every** slab.

For a short self-contained version of that bound, let v run over an affine blocking set of size t and form the polynomial ∏_v (B−v·X). As a function on F_q^(r+1) it is zero whenever X≠0, and equals B^t when X=0. Its unique reduced representative is B^u∏_i(1−X_i^(q−1)), with 1≤u≤q−1 and u≡t mod (q−1). Its degree is at least 1+r(q−1), while reduction modulo the field equations does not increase degree. Therefore each slab needs that many points and the combined lower bound equals the decoder budget.

When d=1 this agrees with Lagrange; when r=1 it agrees with the projective count. The intermediate dimensions require the slab constraints as well as the affine graph chart.

## Decoder replay

The math is over every finite field; the script below uses prime fields and checks the decoder on varied full-rank systems plus an exact worst-case transcript for each parameter pair.

~~~js
function trial(q,m,d,H){
 const mod=x=>(x%q+q)%q, inside=x=>H.every(row=>mod(row.reduce((s,v,j)=>s+v*x[j],0))===0);
 let B=[],A=[],count=0,expansion=[];
 for(let i=0;i<m;i++){
   const x=Array.from({length:m},(_,j)=>+(j===i)), span=[];
   function go(t,w){if(t===B.length){span.push(w);return;}
     for(let a=0;a<q;a++)go(t+1,w.map((v,j)=>mod(v+a*B[t][j])));
   }
   go(0,Array(m).fill(0));
   let hit=null;
   for(let j=0;j<span.length;j++) {
     const y=x.map((v,t)=>mod(v-span[j][t]));
     if(B.length===d&&j===span.length-1){hit=y;break;}
     count++;if(inside(y)){hit=y;break;}
   }
   if(hit)A.push(hit);else{expansion.push(span.length);B.push(x);}
 }
 if(A.length!==m-d||B.length!==d||A.some(x=>!inside(x)))throw Error('basis');
 const E=(q**d-1)/(q-1), bound=(m-d)*(q**d-1)+E;
 if(count>bound||expansion.reduce((s,t)=>s+t,0)!==E)throw Error('budget');
 return count;
}
let count=0;
for(const q of [2,3,5])for(let m=2;m<=6;m++)for(let d=1;d<m;d++){
 // H has an identity block; vary it by invertible column operations.
 for(let n=0;n<32;n++){
   const H=Array.from({length:d},(_,i)=>Array.from({length:m},(_,j)=>j<d?+(i===j):q-1));
   if(n)for(let t=0;t<3*m;t++){
       const i=(13*n+7*t+t*t)%m,j=(31*n+5*t+3*t*t+1)%m;
       if(i!==j)for(const row of H)row[i]=(row[i]+(1+n%q)*row[j])%q;
   }
   const v=trial(q,m,d,H);
   if(!n&&v!==(m-d)*(q**d-1)+(q**d-1)/(q-1))throw Error('sharp transcript');
   count++;
 }
}
console.log(count+" exact decoder trials");
~~~
