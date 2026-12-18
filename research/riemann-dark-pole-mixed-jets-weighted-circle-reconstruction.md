# Pair jets recover the circle hidden by a locked Dirichlet wave

Hadamard's [square example and mixed-jet formula](https://github.com/eliottcassidy2000/math/blob/92555c053a7d3be0991c9d31f36474a33e7d699a/research/tournament-clock-hidden-mass-mixed-jet-order.md) distinguish sides from diagonals. The general result is an inverse theorem: the leading single and pair jets reconstruct the marked circle, up to rotation and reflection, in a metric that need not be the physical phase spacing. They also predict every higher leading mixed jet.

## Formula

Consider a period-p recurrence x_(j+1)=(d−λm_j)x_j−x_(j−1) with m_j>0, at λ=λ₀>0. Let the nonzero real solution x have at least one marked zero and satisfy x_(j+p)=ε x_j with ε=±1. Write Z for any selected nonempty subset of its named zero phases. Define the strictly positive weight of a gap between successive selected sites to be the sum of m_t x_t² on its open interior. Each interval has a nonzero site because adjacent zeros would force x=0. Put W=Σ_(one period) m_t x_t². Give the marked circle circumference 1 and divide every gap weight by W; denote the resulting directed fraction on an arc i→j by u_ij.

For a nonempty S⊂Z, let J_S be the coefficient of (λ−λ₀)^|S| in the mixed finite difference of the trace obtained by adding 1 to each chosen mass separately (or the corresponding mixed derivative with respect to the marked masses). Then
```
ε^(|S|−1) J_S / ∏_(i in S) J_{i} = ∏_(successive i→j in S) u_ij.
```
A singleton has one arc of weight 1.

**Proof.** Write A_i=x_(i+1) for chosen zero i. On the lifted open interval (i,j), solve the recurrence y with initial values 0,A_i independent of λ. At λ₀, y=x there. For z=∂_λ y, the difference of the consecutive discrete Wronskians x_t z_(t+1)−x_(t+1) z_t is −m_t x_t², and the initial Wronskian is zero. At the right endpoint x_(j−1)=−A_j and x_j=0, hence z_j=(Σ_(i<t<j)m_t x_t²)/A_j. The open-gap continuant is y_j/A_i, so its derivative is the same sum divided by A_i A_j. Expand the transfer trace in the marked changes: each chosen matrix changes by −λ E_11, and E_11 B E_11=B_11 E_11 leaves the product of the open-gap continuants. The displayed result follows: one arc wraps around and A_(i+p)=ε A_i. In particular J_i=−λ₀ ε W/A_i², so even ε can be read from its negative sign.

## Inverse and read budget

For a pair, form Q_ij=ε J_{ij}/(J_iJ_j). It is u_ij(1−u_ij), so (1−√(1−4Q_ij))/2 gives the shorter weighted distance. Put one marked point at 0 and read its distances to all others. With at least three points, one of those others is not antipodal; place it at its positive distance to fix a reflection convention. For every remaining point with distance t∈(0,1/2), its candidates are t and −t; their distances to the second anchor differ. Indeed, equality of the corresponding cosines would give sin(2πt)sin(2πs)=0, where s is the second anchor's distance to 0, a contradiction. An antipodal point already has only one candidate.

Thus n named zeros need at most **2n−3 pair jets** for n≥2, after the n singleton calibrations. The bound here is sufficient, not a lower bound. Knowing the reconstructed circular order and weighted arcs gives every leading mixed coefficient by the product formula. Neither the orientation nor the microscopic mass distribution of an open gap is asserted to be recovered by these data. The physical chord of this reconstructed unit-circumference circle has length sin(πu)/π; it can differ from the chord obtained by spacing the phases uniformly.

This is the named-state vs pooled-state distinction from the [rooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/91ba0d2c570458b079b57dea539f8f107355407a/concepts/rooted-cycle-observations/closed-dark-pole-sharp-trace-curvature.md): one scalar curvature sees an aggregate; individually marked pair responses retain the weighted cycle. The [odd-clock density result](https://github.com/eliottcassidy2000/math/blob/5677e7b06b2e4528d47c4debce7fea00406aaa0f/research/riemann-odd-dirichlet-two-period-density-equality.md) instead describes the unweighted phase gaps. This comparison does not identify an arithmetic shtuka.

## Replay

Below: 12,943 singleton, pair and triple trace checks, including a nonalternating example with unequal A_i. All alternating examples have integer data; the unequal-amplitude example uses floating-point thirds and a tolerance. The proof above is exact.

```js

const kmax=3, zero=()=>[0,0,0,0], one=()=>[1,0,0,0];
const lin=(u,v,a,b)=>u.map((x,i)=>a*x+(i?b*u[i-1]:0)-v[i]);
function tr(d,L,m,marks){
 let a=one(),b=zero(),c=zero(),e=one();
 for(let j=0;j<m.length;j++){let u=m[j]+Number(marks.includes(j));[a,b,c,e]=[lin(a,c,d-L*u,-u),lin(b,e,d-L*u,-u),a,b]}
 return a.map((x,i)=>x+e[i]);
}
function check(d,L,x,eps,m){
 const Z=x.flatMap((v,j)=>v===0?[j]:[]),p=x.length;
 function leading(S){
 let a=zero();for(let mask=0;mask<(1<<S.length);mask++){
 let U=S.filter((_,i)=>mask>>i&1),sgn=(-1)**(S.length-U.length); tr(d,L,m,U).forEach((v,i)=>a[i]+=sgn*v);
 }
 let z=(-L)**S.length*eps;
 for(let i=0;i<S.length;i++){let j=S[i], h=S[(i+1)%S.length], H=h>j?h:h+p;
  let weight=0;for(let t=j+1;t<H;t++)weight+=m[t%p]*x[t%p]**2;
  z*=weight/x[(j+1)%p]**2;
 }
 for(let i=0;i<S.length;i++)if(Math.abs(a[i])>1e-7)throw [S,a];
 if(Math.abs(a[S.length]-z)>1e-7*Math.max(1,Math.abs(z)))throw [S,a,z];
 }
 let count=0;
 for(let i=0;i<Z.length;i++){leading([Z[i]]);count++;for(let j=i+1;j<Z.length;j++){leading([Z[i],Z[j]]);count++;for(let k=j+1;k<Z.length;k++){leading([Z[i],Z[j],Z[k]]);count++;}}}
 return count;
}
let count=check(4,1,[0,1,2,0,-2,-3,0,3,-1],1,[1,2,3.5,5,2.5,10/3,2,13/3,7]);
for(let n=2;n<=12;n++)for(let r=0;r<12;r++){
 let x=Array.from({length:2*n},(_,j)=>j%2?(-1)**((j-1)/2):0);
 let m=x.map((v,j)=>v?2:1+(j*r+3*j*j+r)%7); count+=check(2,1,x,(-1)**n,m)
}
console.log(count);
```
