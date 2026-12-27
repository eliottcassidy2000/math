# The opposite-residue cubic clock: exact ramified ring, filtration, exponent and Smith ladders

Let N be divisible by 3, s=v_3(N)>=1, and f=1+X^a+X^b with distinct shifts modulo N, gcd(a,b,N)=1, and {a mod 3,b mod 3}={1,2}. Write bar for X->X^-1, u,v>=1, m=min(u,v), r=m−1. This treats the 3-primary completed common ring, not the other bad-characteristic factors when primes besides 3 divide N.

**Exact normal ring**

    R_s,m = Z_3[X]/(Phi_3(X)^m, X^(3^s)-1).

In z=X−1 coordinates put Y=Phi_3(X)=z²+3z+3 and
    g_s=(X^(3^s)−1)/Y=(X−1) product_(j=2)^s Phi_(3^j)(X).
Then R_s,m=Z_3[z]/(Y^m,Y g_s). Its torsion ideal I=(Y) satisfies

    R_s,m / I = O=Z_3[z]/(z²+3z+3),
    I^j ≅ Z_3[X]/(Y^(m−j),g_s)  as modules, 1<=j<=m,
    log_3 |I^j|=(m−j)(2s−1).
    I^j / I^(j+1) ≅ O/(3^(s−1) z) for 1<=j<m.

In particular the additive group has free rank two and torsion length r(2s−1); the torsion ideal has nilpotence index m (for m>=2) and **no ring section** of the map to O exists when m>=2. Its exact additive exponent is 3^(r+s−1) when r>=1. This is not a pair of split simple roots and not the finite separated-root ring.

## 1. Reduction of powered clock overlap

Because a,b are opposite nonzero residues, the polynomial f is divisible over Z[X] by Y; the integral quotient has value f(1)/Y(1)=1 at X=1. The same holds for the Laurent converse (its Y factor can differ by a unit X-power). In the common quotient modulo 3, the unpowered identity X^3=1 from [Fermat S355](https://github.com/eliottcassidy2000/math/commit/983d9faf2e875977e9945b4dfbdd6e5c02e0ee6f) implies the only residual root is X=1. Raising ideals to positive powers does not change that support. Thus both quotients by Y are units on the common 3-adic local sector. The two powers reduce to the smaller power Y^m. Conversely the quotient by Y^m in Z_3[X] has sole residue root 1, where these units stay units, so this reduction is an isomorphism. Factor X^N−1=(X^(3^s)−1) times a polynomial with value N/3^s at X=1, also a unit. This proves the normal ring without a rational diagonalization.

## 2. Torsion, multiplication, and obstruction to splitting

The map to O is onto and generically an isomorphism over Q_3 because g_s and Y are coprime. Its kernel I is therefore exactly the torsion. For j>=1, multiply a polynomial h by Y^j. The kernel condition is Y^(j−1)h? More explicitly, Y^j h lies in (Y^m,Yg_s) iff Y^(j−1)h lies in (Y^(m−1),g_s). The intersection of (Y^j) and (Yg_s) inside Z_3[X] is (Y^j g_s): polynomial divisibility by monic Y^(j−1), coprime to g_s over Q_3, forces the remaining factor to be divisible by Y^(j−1) over Z_3[X]. Adding the ideal (Y^m), contained in (Y^j), proves the asserted kernel (Y^(m−j),g_s).

Modulo Y, X is a primitive cube root, so g_s=3^(s−1)(X−1) in O. The root difference z is a uniformizer, satisfying z²=−3(z+1), and Norm(z)=3. Multiplication by g_s on the free rank 2d lattice Z_3[X]/Y^d has determinant of valuation d(2s−1), either by filtering by Y or by the resultant. This gives the lengths and successive layers, with multiplication inherited from powers of Y. In particular the associated graded ring for I has degree-zero O and relation 3^(s−1)z T=0, T^m=0, where T is the image of Y in degree one.

The actual ring is local with maximal ideal (3,z); I is nilpotent but nonzero for m>=2. Any lift of the cubic root X modulo I is X+Y U. Substituting,

    Phi_3(X+YU)=Y[1+(2X+1)U+YU²].

The bracket is a unit, since 2X+1 and Y belong to the maximal ideal. Hence the expression is nonzero, and no section O->R_s,m of the natural quotient can exist. The direct sum of its free and finite additive groups is not a ring splitting.

## 3. Two-variable Smith bounds

The finite torsion is the cokernel of multiplication by g_s on Z_3[X]/Y^r, a free rank 2r lattice. Its number of nonzero Smith exponents is exactly

    min(2r,3^s−2),

because g_s reduces mod3 to z^(3^s−2), whereas Y^r reduces to z^(2r). The total is r(2s−1) as above.

For r fixed, all 2r Smith exponents (include zeros) shift up by precisely one upon s->s+1 whenever r<=3^s. Indeed with A=X^(3^s)−1,

    g_(s+1)=g_s(3+3A+A²).

In the quotient by Y^r, A² reduces mod3 to z^(2·3^s), hence is divisible by 3. For r>=2, the polynomial remainder of A² modulo monic Y^r evaluates at X=1 to a multiple of 3^r (because A(1)=0); its quotient by 3 thus evaluates to a multiple of 3. Therefore 1+A+A²/3 is a unit in this local ring. For r=1, A is zero there. So the multiplication matrix changes only by the scalar 3 and a unimodular factor. This is a sufficient stable threshold; no necessity is asserted. At s=1 the Smith list is 2r−1 zeros followed by r, since g_1=X−1 and the quotient is Z_3/(3^r). In particular for r<=3 and all s the list is (s−1 repeated 2r−1 times, r+s−1).

A second description exchanges the polynomial roles: the same finite ring is the cokernel of Y^r on the monic order A_s=Z_3[X]/g_s, of rank 3^s−2. Embed it by evaluation into

    B_s=Z_3 × product_(j=2)^s O_j,
    O_j=Z_3[zeta_(3^j)].

This is an integral lattice embedding, not an integral CRT isomorphism. Each O_j is totally ramified of rank e_j=2·3^(j−1), with uniformizer pi_j=zeta_(3^j)−1 (use the Eisenstein polynomial Phi_(3^j)(1+z); see standard [cyclotomic resultant formula](https://doi.org/10.1090/S0002-9939-1970-0251010-X), or the direct factors below). The conductor on each component is exactly the product of the other monic factors evaluated at its root: an isolated polynomial value must be divisible by the other factors over Q_3, hence by monic division over Z_3, and the reverse inclusion is given by literal multiplication. At X=1 the conductor is (3^(s−1)); at the jth component its uniformizer valuation is

    c_j = 3^(j−1)−2+(s−j)e_j.

Indeed X−1 contributes 1, every earlier factor Phi_(3^i) for 2<=i<j contributes 3^i−3^(i−1), and every later factor evaluates to 3. Consequently

    3^(s−1) B_s ⊆ A_s ⊆ B_s,

and the exponent s−1 cannot be reduced, by the root-one conductor.

On B_s multiplication by Y^r has exponent r at the root-one component and the following exact list at component j: e_j−w_j copies of q_j, w_j copies of q_j+1, where 2r=e_j q_j+w_j, 0<=w_j<e_j. This uses valuation v_pi(Y)=2 at j>=2. The two ordered Smith lists on A_s and B_s differ coordinatewise by at most s−1, padding zeros if comparing to the 2r-dimensional presentation. To prove it, write S for the inclusion matrix between bases. Both S and 3^(s−1)S^-1 are integral. Then 3^(s−1) M_A=(3^(s−1)S^-1)M_B S, and the converse identity follows by swapping. Multiplication on either side by an integral matrix cannot reduce any ordered Smith exponent of a nonsingular matrix (image inclusion or transpose). These inequalities give the stated two-sided bound. Thus for fixed s the individual slopes as r grows are exactly 1 once and 1/3^(j−1) with multiplicity e_j, with bounded integral corrections caused by conductor gluing.

**Exact largest exponent.** The upper bound r+s−1 follows immediately from the conductor comparison. For s=1 it is clear; for r=1 the matrix is multiplication by 3^(s−1)z in O, giving (s−1,s). For r>=2,s>=2, suppose 3^(r+s−2) annihilates this ring. Then 3^(r+s−2)/Y^r would belong to A_s, viewed in B_s⊗Q_3. Its X=1 component is 3^(s−2); every other component is divisible by 3^(s−1), because r+s−2−r/3^(j−1)>=s−1. The latter components supported off X=1 belong to A_s by the conductor bound, so subtract them. This would isolate 3^(s−2) at X=1 in A_s, contradicting the exact conductor there. This proves the claimed exact maximal torsion exponent, without determining each lower Smith exponent in the finite transition range.

## 4. Exact modular Smith replay

For r=1..12 and s=1..5, the following exact BigInt calculation confirms all 60 lengths, nonzero counts and maximal exponents, all coordinatewise conductor bounds, and 36 stable shifts. The matrices are computed on the monic Y^r quotient, not by rational numerical roots. Example at r=4, s=2 the list is (0,1,1,1,1,1,2,5), so simply multiplying the s=1 Smith list by 3 fails outside the stable threshold.

```js
function v3(x){if(x===0n)return Infinity;let v=0;while(x%3n===0n){x/=3n;v++}return v}
function eg(a,b){if(!b)return[a,1n,0n];let[g,x,y]=eg(b,a%b);return[g,y,x-a/b*y]}
function mulraw(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
function smith(r,s){
 let P=[1n];for(let i=0;i<r;i++)P=mulraw(P,[1n,1n,1n]);
 let n=2*r,M=3n**BigInt(r*(2*s-1)+1),mod=x=>(x%M+M)%M;
 function red(c){c=c.map(mod);for(let i=c.length-1;i>=n;i--){let t=c[i];if(t)for(let j=0;j<n;j++)c[i-n+j]=mod(c[i-n+j]-t*P[j])}c.length=n;for(let i=0;i<n;i++)c[i]??=0n;return c}
 function mul(a,b){return red(mulraw(a,b))}
 function pow(a,k){let out=[1n];while(k){if(k&1)out=mul(out,a);a=mul(a,a);k>>=1}return out}
 let q=red([-1n,1n]);for(let j=2;j<=s;j++){let t=pow([0n,1n],3**(j-1)),tt=mul(t,t);q=mul(q,red(tt.map((v,i)=>v+(t[i]??0n)+(i===0?1n:0n))))}
 let A=Array.from({length:n},()=>Array(n).fill(0n));for(let j=0;j<n;j++){for(let i=0;i<n;i++)A[i][j]=q[i];q=mul(q,[0n,1n])}
 let vals=[];for(let j=0;j<n;j++){
  let best=Infinity,pos;for(let i=j;i<n;i++)for(let k=j;k<n;k++){let v=v3(A[i][k]);if(v<best){best=v;pos=[i,k]}}
  if(!pos)throw Error("singular");let [i,k]=pos;[A[i],A[j]]=[A[j],A[i]];for(let row of A)[row[k],row[j]]=[row[j],row[k]];
  let d=3n**BigInt(best),inv=eg(A[j][j]/d,M/d)[1];
  for(let i=j+1;i<n;i++){let c=mod((A[i][j]/d)*inv);for(let k=j;k<n;k++)A[i][k]=mod(A[i][k]-c*A[j][k])}
  vals.push(best)
 }
 return vals;
}
for(let r=1;r<=12;r++)for(let s=1;s<=5;s++){
 let a=smith(r,s);if(a.reduce((p,q)=>p+q,0)!==r*(2*s-1)||a.at(-1)!==r+s-1||a.filter(x=>x>0).length!==Math.min(2*r,3**s-2))throw Error("length or extremum");
 let b=[r];for(let i=2;i<=s;i++){let e=2*3**(i-1),q=Math.floor(2*r/e),w=2*r%e;b.push(...Array(e-w).fill(q),...Array(w).fill(q+1))}
 b.sort((a,b)=>b-a);let A=a.slice().reverse();for(let j=0;j<Math.max(A.length,b.length);j++)if(Math.abs((A[j]??0)-(b[j]??0))>s-1)throw Error("conductor");
 if(s<5&&r<=3**s&&!a.every((v,j)=>v+1===smith(r,s+1)[j]))throw Error("shift");
}
```

## Archive connections

- [Fermat S355 composite integral overlap](https://github.com/eliottcassidy2000/math/commit/983d9faf2e875977e9945b4dfbdd6e5c02e0ee6f) gives the unpowered common cubic sector; the present chart gives every power on its 3-adic branch and isolates non-split torsion.
- [Radial Smith ladder](https://github.com/eliottcassidy2000/math/commit/ad744416b4cfa931ecd01c03a45085c70cfe4f7a) is related through the stable valuation increments; here the local conductor bounds the discrepancy from normal branches.
- [Mixed nilpotent wedge ranks](https://github.com/eliottcassidy2000/math/commit/a97160cd2a5cf20880f37da22b3d7a2a306f70cd) keeps multiplication between flags; here the associated graded layers do not split the actual ring, as the cubic-lift obstruction proves.

This is the ramified 3-adic part, not a classification of the global powered common ring at every prime. It does not identify any analytic absolute-shtuka chart.
