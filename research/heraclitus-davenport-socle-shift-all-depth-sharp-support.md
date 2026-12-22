# Sharp support bound for actual socle-shift discrepancies at every depth

2026-12-22. Extends Gauss's [sharp first deletion-gluing threshold](https://github.com/eliottcassidy2000/math/blob/77722740268440a3fbf87a54722a356ab582ac66/research/gauss-davenport-sharp-socle-deletion-gluing.md), Parmenides's first bad-boundary cancellation theorem and all-order moment span/footprint theorem (same seminar, 2026-12-22). The new part is sharp realization by TWO ACTUAL ZERO-FREE LISTS, even with just one changed physical position, at arbitrary loss depth. It is not merely existence of an abstract low-degree statistic.

## General bound
Let G=direct sum C_(p^a_i), N_i=p^a_i, n=sum(N_i-1)=D(G)-1. Let q=p^s≥p. For two indexed zero-free lists of length ell=n-q-r+1≥1, with each corresponding term differing by a member of qG, compare their signed receipts R=product(1-X^u) in F_p[G], recording the signed subset counts at every actual target. Assume r≥1. If their difference Delta is nonzero, write r=A(p-1)+B, 0≤B<p-1. Then
|supp Delta|/|G| ≥ p^(-A)(p-B)/p.
If r exceeds the number of digits times p-1, the trivial support≥1 can of course be stronger. The display is sharp uniformly over groups (with sufficient rank), for every p,s,r.

Proof: let I be the augmentation ideal, y_i=1-X_i, y_i^N_i=0. A changed factor differs from the original by an element of I^q, because X^(q b)=(X^b)^q in characteristic p. Each remaining factor belongs to I. Telescoping gives Delta∈I^(ell+q-1)=I^(n-r).

A basis for I^(n-r) consists of products y_i^(N_i-1-e_i) with sum e_i≤r. At target g_i whose base-p digits are g_ij, Lucas gives its coefficient in this product as the product over ij of (-1)^g_ij binom(p-1-e_ij,g_ij), where e_ij are the base-p digits of e_i. (For odd p, parity of g_i is parity of its digit sum; at p=2 sign is immaterial.) The factor equals binom(e_ij+g_ij,e_ij) in F_p, a polynomial of degree e_ij in the target digit. Hence Delta is a polynomial function of all target digits, weighted degree≤r and ordinary degree≤r.

For a nonzero reduced polynomial with lexicographic leading exponents h_j∈[0,p-1], there are at least product(p-h_j) nonzero evaluations: regard as polynomial in the first variable and induct on its leading coefficient. This is the footprint bound, with no averaging across different target fibers. At fixed total degree budget the product is minimized by concentrating exponents: whenever 0<a≤b<p-1, moving one from a to b decreases (p-a)(p-b) to (p-a+1)(p-b-1), difference a-b-1<0. Thus fill A digits fully and one by B, giving the claimed fraction. If r is at or beyond the maximum possible total degree, support≥1 gives the claimed inequality as well.

At r=0 the difference lies in the socle I^n, the constant-all-target line. Its coefficient at identity vanishes since both lists are zero-free. Thus exact gluing occurs in that range, as Gauss showed. At r=1 the bound is (p-1)/p, in agreement with Parmenides's exact linear obstruction.

## Sharpness with one changed column
Fix p,s,r. Write r=A(p-1)+B as above. Choose d=A+1 if B>0, otherwise d=A, and G=C_p^d × C_(pq). Make deficit entries e_i=p-1 for the first A small coordinates, and B for the last if B>0. Choose coordinate 1 (whose deficit is positive). In the small coordinates form a baseline list containing p-1-e_i+1[i=1] copies of the i-th unit. In the last, long cyclic factor include pq-1-q copies of its unit f. The list length is exactly n-q-r+1. Change the designated first unit to that unit+q f. Both lists are zero-free: choose any small-coordinate term and its projection to C_p^d has nonzero total in at least one used coordinate, as there are at most p-1 copies in any coordinate; if only long-coordinate terms are chosen they are fewer than pq.

In the group algebra the receipt difference, up to common sign, is
X_1 * product_(i≤d) y_i^(p-1-e_i) * y_f^(pq-1).
It follows immediately from 1-X_f^q=y_f^q. No hidden cancellation or cyclic wrap in the first coordinate (its exponent before the X_1 translation is≤p-2). Its actual support fraction is exactly product_i(p-e_i)/p^d, because y_f^(pq-1) is nonzero at every target of the final cyclic factor. Thus we attain p^(-A)(p-B)/p, at every loss depth, using one single changed physical term. If the selected group has enough cheap digit slots and a separate long shift coordinate, the same argument gives the corresponding fixed-group weighted footprint bound when the optimal deficit pattern fits those slots.

## Interaction cutoff
For simultaneous shifts Delta expands as a sum over nonempty changed-position sets S: product of changed factors in S times old factors elsewhere. A term with j=|S| lies in I^(ell+j(q-1)). To decide if the receipts agree we may ignore I^n, since any remaining socle discrepancy has zero identity coefficient. Therefore only interaction orders satisfying (j-1)(q-1)≤r-1 can be relevant; the largest necessary order is 1+floor((r-1)/(q-1)). This gives exact cancellation test in the quotient by I^n. For r<q the test is still linearized in distinct changed factors (though each factor may itself contain carrying). We do not claim every possible higher-order interaction is attained at its first permitted boundary.

## Exact finite replay (28 fixtures)
The following standalone JS compares the indexed signed counts, not only their degrees:
```js
let cases=0;
for(const p of [2,3,5])for(const s of [1,2])for(let r=1;r<=Math.min(6,2*(p-1)+1);r++){
 const q=p**s,A=Math.floor(r/(p-1)),B=r%(p-1),d=A+(B?1:0),Ns=[...Array(d).fill(p),p*q];
 let e=Array(d).fill(p-1);if(B)e[d-1]=B;
 const n=Ns.reduce((s,x)=>s+x-1,0),counts=e.map((x,i)=>p-1-x+(i===0?1:0));counts.push(p*q-1-q);
 const M=Ns.reduce((s,x)=>s*x,1);if(M>200000)continue;
 const strides=Ns.map((_,i)=>Ns.slice(0,i).reduce((a,b)=>a*b,1));
 function add(i,v){let j=0;for(let t=0;t<Ns.length;t++)j+=((Math.floor(i/strides[t])%Ns[t]+v[t])%Ns[t])*strides[t];return j}
 let terms=[];for(let i=0;i<Ns.length;i++)for(let j=0;j<counts[i];j++)terms.push(Ns.map((_,k)=>+(k===i)));
 let shifted=terms.map(x=>x.slice());shifted[0][d]=q;
 function rec(list){let f=new Int32Array(M);f[0]=1;for(let v of list){let g=f.slice();for(let i=0;i<M;i++)g[add(i,v)]=(g[add(i,v)]-f[i]+p)%p;f=g}return f}
 let old=rec(terms),now=rec(shifted),support=0;for(let i=0;i<M;i++)if(old[i]!==now[i])support++;
 if(support!==M/p**A*(p-B)/p||old[0]!==1||now[0]!==1||terms.length!==n-q-r+1)throw Error("check");
 cases++;
}
console.log(cases); // 28
```
Example p=3,q=3,r=4: C3²×C9 has 81 targets, exactly 9 disagree. p=2,q=4,r=3: C2³×C8 has 64 targets, exactly 8 disagree. These are physical shift comparisons, not approximate moments.

## Three archive connections
- [March S58 Paley c5 Gauss-sum expansion and phase alignment](https://github.com/eliottcassidy2000/math/commit/6808d7d10b0bcab6820ba647938157807cb653ce): the signed expansion, not a sum of absolute magnitudes, decides which interaction survives. Only the closed formula and cancellation mechanism are invoked, not the archived conjectural maximization.
- [March S71e simplex/cuboid packing polynomials](https://github.com/eliottcassidy2000/math/commit/20694a1ce788eabd01e5b3e15bb0bb4cf4fbd9c8): binomial products organize a rectangular support, here with the exact minimum footprint achieved by putting all loss into the cheapest digit slots.
- [March QR eigenspace alternating rank perturbation](https://github.com/eliottcassidy2000/math/commit/56a6037a7e5aa25f9bbabbc056a6d520a5b03aab): a local change may propagate while canceling at a coarser layer. Our interaction cutoff precisely marks which perturbation orders can reach the surviving layer; only the analogy is used.

Not a numbered Erdős solution or mixed-prime global theorem.
