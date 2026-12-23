# Note 204: exact complete two-coordinate parity-list gluing and minimum explanation count

2026-12-23. [Source 000204](https://github.com/anthropics/crypto-notes/tree/main/notes/000204-testable-codes-log-redundancy): README, construction, local list uniqueness and full light-window covering/section proof read; heavy windows, main test and central extension appendix overview sampled. No Lean rerun. The source's special label space prevents incompatible sheet transport. The following is an exact elementary result in a different model: all two-coordinate projection lists of a set of binary words, with arbitrary collisions interpreted modulo 2. It does not assert a new local testability bound.

## Syndrome of complete pair lists

Let S be a set of distinct words of F_2^n (including possibly the empty set of words or the zero word). On projection to two coordinates, retain exactly the local patterns occurring an odd number of times. Prescribe every pair list with compatible unary projections and total parity tau in F_2. This data is specified exactly by a symmetric binary n-by-n matrix G and tau: G_ii is the parity of words having bit i equal to 1, and G_ij is the parity of their joint 11 pattern. Indeed every other local pattern parity follows by inclusion-exclusion in F_2. For a list of q words as rows of B, the condition is

    B^T B = G,   q mod 2 = tau.

Write r=rank G and call G alternating if its diagonal is all zero. Every consistent complete pair syndrome is realizable, and the exact minimum list length is

* r=0: q=tau;
* G nonalternating: q is the smallest integer >=r of parity tau;
* G alternating with r>0: q=r+1 for odd tau, and q=r+2 for even tau.

The last line means the ambient parity and alternating nature jointly contribute a genuine extra row, not an ordinary rank deficiency.

Proof: for nonalternating symmetric G, quotient by the radical to a nondegenerate nonalternating form, which admits an orthonormal basis. To see this, repeatedly split unit-norm vectors. If an alternating hyperbolic plane remains with an already selected unit e, and plane basis a,b, then e+a,e+b,e+a+b give three orthogonal unit vectors. Therefore G is a Gram matrix in the standard dot product of dimension r; append a zero row if a parity correction is needed. Rank gives the lower bound.

If G is alternating, its images must lie in the even-coordinate-sum subspace U of F_2^q. For odd q this is a nondegenerate alternating space of dimension q-1; for even q its radical is the all-ones vector j and the quotient has dimension q-2. Thus r<=q-1 or r<=q-2 respectively. Conversely embed the nondegenerate symplectic quotient of G into U (odd q) or into a linear complement of j in U (even q), which has the required nondegenerate form. All factors achieving the stated minimal length have distinct rows: if two rows were equal they could be removed in pairs without changing either invariant, contradicting the lower bound. In particular the sets, not merely multisets, achieve the formulas.

## Exact number of minimum explanations

Let O(r) denote the order of the orthogonal group of the dot product on F_2^r. Set O(0)=O(1)=1 and for r>=2,

    O(r)=(2^(r-1)-[r odd])*O(r-1).

For even r set Sp(0)=1 and Sp(r)=(2^r-1)*2^(r-1)*Sp(r-2). These are group orders: orthogonal matrices are orthonormal bases, whose first vector may be any unit vector except the characteristic vector j when r is odd and >1 (its orthogonal complement is alternating); the symplectic recurrence chooses a nonzero first vector and a partner with pairing one.

The number of *sets* of rows attaining the minimum q is

* r=0: 1;
* nonalternating G, q=r: O(r)/r!;
* nonalternating G, q=r+1: (2^(q-1)-[q odd])*O(r)/q!;
* alternating G, q=r+1 odd: Sp(r)/q!;
* alternating G, q=r+2 even: 2^n Sp(r)/q!.

For the first nonalternating case, maps from coordinate space factor through the nondegenerate quotient of G, and its isometries to the ambient dot product give all B. For q=r+1 the column image has dimension exactly r (dimension q would force Gram rank q) and is nondegenerate. Its orthogonal complement is a unit line. The complement of that unit line must itself be nonalternating, equivalent to excluding j when q is odd. There are the stated number of permissible unit vectors, and O(r) isometries to their orthogonal hyperplanes. For alternating G at odd q, the image fills U, giving Sp(r) choices. At even q=r+2, the projected column map into U/<j> must be a surjection preserving G and factors through its radical quotient, giving Sp(r) choices. Choose any one linear lift, then add j times an arbitrary linear functional on all n original coordinates, giving exactly 2^n choices. This is the genuine *hidden radical register*: in the even alternating case an extra row-parity choice no longer factors through just the rank quotient.

Finally divide by q!, since the rows are distinct and a set corresponds to q! orderings of its matrix. This distinction is invisible to ordinary rank alone. Example G alternating of rank 2 on n=2: odd minimum 3 rows, unique explanation; even minimum 4 rows, unique explanation. On n=3 with the same rank, the odd minimum remains unique, while the even minimum has two explanations. For n=4 and rank 4 alternating, odd minimum five has 6 explanations, even minimum six has 16; both formulas include all possible named coordinate kernels.

## Exhaustive replay

Enumerated every set of binary words through n=4: 4+16+256+65536=65812 sets, 2196 possible (G,tau) data across the four dimensions. For each syndrome, recorded smallest cardinality and count of sets of that cardinality, checked both formulas.
```js
let checks=0;for(let n=1;n<=4;n++){let N=1<<n,es=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)es.push([i,j]);let gram=Array.from({length:N},(_,x)=>es.reduce((s,[i,j],k)=>s|(((x>>i&1)&(x>>j&1))<<k),0));let map=new Map();for(let set=0;set<1<<N;set++){let G=0,q=0;for(let i=0;i<N;i++)if(set>>i&1){G^=gram[i];q++}let key=G*2+(q&1),o=map.get(key);if(!o||q<o.q)map.set(key,{q,c:1});else if(q===o.q)o.c++}let fact=x=>x===0?1:x*fact(x-1),O=x=>x<=1?1:(2**(x-1)-(x&1))*O(x-1),Sp=x=>x===0?1:(2**x-1)*2**(x-1)*Sp(x-2);for(let [key,o] of map){let G=key>>1,tau=key&1,rows=Array(n).fill(0),alt=true;for(let k=0;k<es.length;k++)if(G>>k&1){let [i,j]=es[k];rows[i]|=1<<j;rows[j]|=1<<i;if(i===j)alt=false}let r=0;for(let j=0;j<n;j++){let i=rows.findIndex((x,k)=>k>=r&&(x>>j&1));if(i<0)continue;[rows[i],rows[r]]=[rows[r],rows[i]];for(let k=0;k<n;k++)if(k!==r&&(rows[k]>>j&1))rows[k]^=rows[r];r++}let q,c;if(r===0){q=tau;c=1}else if(!alt){q=r+((r&1)!==tau);c=q===r?O(r)/fact(q):(2**(q-1)-(q&1))*O(r)/fact(q)}else{q=r+(tau?1:2);c=tau?Sp(r)/fact(q):2**n*Sp(r)/fact(q)}if(q!==o.q||c!==o.c)throw Error(JSON.stringify({n,key,r,alt,tau,q,c,o}));checks++}}console.log(checks)
```

## Crosswalk

* [March S260 cut/cycle GF(2) projection](https://github.com/eliottcassidy2000/math/commit/be630f5abea23a15a40da59770474d9003958c43): the extra radical distinguishes even-order and odd-order shores; here it supplies exactly the missing parity-list row.
* [June S2 Clifford/stabilizer cut-cycle test](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): alternating forms and degenerate symplectic rank enter the count literally.
* [Canonical characteristic-two Frobenius vector](https://github.com/eliottcassidy2000/math/commit/e9adbde07d02c4b25d4701f491dee35b34bfce47): characteristic vector j is the special obstruction to an orthonormal complement, and its presence changes the exact count even at rank fixed.
* Riemann's edge-window homomorphism into symplectic graphs is the special case of partially specified G. This theorem solves the fully specified matrix with all singleton parities allowed; incomplete pair constraints reduce to minimizing the above rank/type formula over symmetric completions. This is a named Gram register, not a solution of the partial-completion optimization problem or the source's LTC theorem.
