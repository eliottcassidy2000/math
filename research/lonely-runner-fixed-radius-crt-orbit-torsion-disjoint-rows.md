# At fixed radius 1/16, joined runner masks create arbitrarily many factors 5, 8 or 9

This strengthens the [variable-radius orbit construction](https://github.com/eliottcassidy2000/math/blob/77f1d4ea4a4fba5d8f1bc8faff82e349fb0e91d6/research/ramanujan-lonely-runner-joined-crt-orbit-smith-law.md) and [triangle mask family](https://github.com/eliottcassidy2000/math/blob/07d5443da1d0c94ed6bacdfe57335b0a34d204d9/research/littlewood-lonely-runner-joined-crt-mask-first-two-torsion-directions.md). For every positive K prime to 7 and not divisible by 8 there is a physical clock at threshold 1/16 with the following Smith cokernels of the **joined bad** mask:
 
- three speeds: (Z/9)^K;
- four speeds: (Z/8)^K;
- five speeds: (Z/5)^K.

There is no free part in any of these examples. Every input runner separately has full and saturated integer row lattice. The row lattice of the union is the image of a much smaller explicitly repeated orbit matrix, despite the Boolean union being nonlinear in general.

## Keep a companion register to make the hits disjoint

Take n=7K, m=16n+1, Q=mn. On the CRT clock use rows modulo m and columns modulo n. The centered bad product interval is [-B,B] with B=floor((Q−1)/16). Its length H=2B+1 differs from mn/8 by at most 1. Read the first m consecutive starts a=−B,…,−B+m−1. A row has the products a,a+m,… inside the interval and projects to a consecutive window in the step-m ordering modulo n. Writing H=hm+r, the first r starts give length h+1 and the last m−r give length h. Because n is not divisible by 8, both r and m−r are at least m/8−1≥n. Each length therefore occurs at **all** column starts. Subtracting a short row from a long row with the same start gives a coordinate vector, so the single speed 1 has full integer row lattice. Every CRT unit speed just permutes both registers, hence has the same property.

Let u have coordinates 3 mod 7 and 1 mod K. For a fixed subset S of {0,1,…,5}, choose the speeds v_j whose CRT coordinates are 1 mod m, u^(−j) mod n, j∈S. They are distinct units. In a speed-1 row there are at most ceil(n/8)≤K marks: H/m differs from n/8 by at most 1/m, which cannot cross the next integer. Since m is prime to K, these consecutive row marks have distinct K-coordinates. For an original mark x, the new marks from the speeds are exactly u^j x, j∈S, in the same K-fiber. Two *different original marks* therefore cannot collide anywhere in the union. Within one original mark, take the Boolean union (only relevant at fixed points).

Define C by C_(x,y)=1 if y=u^j x for some j∈S. The preceding disjointness means that the physical joined mask is the **integer product** A C, where A is the speed-1 mask. As A spans Z^n integrally, the row lattice of AC is exactly the row lattice of C. For each K-coordinate, the residue 0 mod 7 is fixed and the other six residues form one cycle (3 has order 6 mod 7). Thus C consists of K singleton blocks and K copies of the 6-by-6 circulant with first support S.

## Unit minors, exact orders and the complement repair

For S={0,1,3}, the cyclic block determinant is −9 and deleting row 0, column 2 gives a unit minor. For S={0,1,2,4}, the determinant is 8 and deleting row 0, column 0 gives a unit minor. For S={0,1,2,3,4}, these values are 5 and 1 respectively. The unit minor makes the cokernel cyclic; the determinant gives its order.

In fact, on these clocks **the safe lattice alone is already the full two-bank lattice**. At every column start there is a short and long original window. Their speed-1 difference is a coordinate vector, so the difference of the corresponding joined safe rows is its image under C up to sign. These images generate the whole bad row lattice. The safe lattice also contains a constant row modulo that lattice, and every safe row is a constant row minus a bad row. This stronger conclusion depends on unit differences at every start; it does not follow from saturation of the original row lattice alone.

Adding *all safe rows* to the bad row lattice amounts to adding the single all-ones vector, since each safe row is a bad row's complement. On each nonsingular circulant block its class has exact order q=|S|: the rational preimage of the constant vector is the constant vector 1/q, uniquely. Singleton blocks contribute nothing. Across K cyclic blocks of order b, the extra relation is diagonal of order q. By rescaling each cyclic generator and subtracting coordinates, the result is (Z/b)^(K−1) ⊕ Z/(b/q). Thus for the 9-bank the last surviving factor is 3; for the 8-bank it is 2; and for the 5-bank this one factor is repaired entirely. The other K−1 copies are untouched.

A sharp repair can also use literal rows of just the original speed-1 mask. Before the complement, exactly K such reads are necessary and sufficient. Indeed the quotient modulo its single residue characteristic has dimension K, each extra row removes at most one direction, and the projected original rows span; select a basis from them. That basis generates the finite prime-power quotient itself, since surjectivity modulo the prime lifts by repeatedly multiplying by the prime. After adding the complement the same argument still requires K additional rows for the 8- and 9-banks, because the constant class vanishes modulo 2 or 3 respectively. It requires exactly K−1 additional rows for the 5-bank. This is the higher-order version of [the joined complement warning](https://github.com/eliottcassidy2000/math/blob/961f9084b4331f58ffdbdf83159bde1bbfa51463/research/hardy-lonely-runner-complement-read-joined-torsion-law.md).

```js
const K=3,n=7*K,m=16*n+1,Q=m*n,W=Math.floor((Q-1)/16);
const mod=(x,k)=>(x%k+k)%k, u=Array.from({length:n},(_,i)=>i).find(i=>i%7===3&&i%K===1%K);
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,b,i)=>s+(i%2?-1:1)*b*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0);
for(const [S,d,j] of [[[0,1,3],-9,2],[[0,1,2,4],8,0],[[0,1,2,3,4],5,0]]) {
 const E=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>+S.includes(mod(j-i,6))));
 if(det(E)!==d||Math.abs(det(E.slice(1).map(r=>r.filter((_,k)=>k!==j))))!==1)throw Error("cyclic block");
 const powers=S.map(j=>u**j%n);
 const v=powers.map(x=>Array.from({length:n},(_,a)=>1+m*a).find(b=>b*x%n===1));
 const rows=new Uint32Array(m), real=new Uint32Array(m);
 for(let t=-W;t<=W;t++) for(const b of powers) rows[mod(t,m)]|=1<<mod(t*b,n);
 for(let t=0;t<Q;t++) if(v.some(b=>{const a=t*b%Q;return 16*Math.min(a,Q-a)<Q;}))
   real[t%m]|=1<<(t%n);
 if(!rows.every((x,i)=>x===real[i]))throw Error("physical union");
}
```

**Archive transfers.** [Named Frobenius power banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/power-incidence-order-shadow-and-named-cycle-types.md) motivate not pooling orders before locating the CRT orbit. [Cap-108 wheel color matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/promote-multi-hits-then-match-distinct-prime-colors.md) motivates certifying that separate original hits cannot collide. [Moving-chart Witt compatibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) motivates distinguishing local saturated rows from the composite's global integral defect. These are explicit finite arithmetic masks, not a classification of all torsion orders at radius 1/16 or a clearance of a lonely-runner prime gate.
