# One relative trace recovers the marked difference of fourth-face defects

For the [five norm-one fourth-face defects](https://github.com/eliottcassidy2000/math/blob/42801a59d78f2c0887bf2db32ad2012841cf5980/research/project11-degree60-fourth-face-residual-norm-one-quadratic.md), write E_c=(y+c)²−1 with c∈F5 and y^5−y=1. Individual norms do not distinguish the choices, and neither does the ordinary pair trace: Tr(E_c E_d)=−1 for every c,d. But **Tr(E_c/E_d)=2(d−c)**. Thus one base-field linear read of the *quotient* recovers the signed difference in the quartic marks, without reconstructing either donor; with either mark fixed it recovers the other.

**Proof.** Tr(y^j)=0 for j<4 and Tr(y⁴)=−1 by summing (y+i)^j over i∈F5, hence the pair-trace claim. Put t=y+d and h=c−d. Then E_c/E_d=1+(2ht+h²)/(t²−1). Partial fractions at ±1 have coefficients with sum 2h. Each fraction 1/(t−a) at a=±1 has trace −1: its conjugate denominators have product (t−a)^5−(t−a)=1, and their logarithmic derivative is −1. As Tr(1)=0, the stated signed formula follows. The zero trace case is exactly equality of the two marked defects, whereas every normalized ratio has norm 1. All these statements are at the first extra digit of the supplied chart, not a reconstruction of higher donor digits or of the Lean-selected pivot.

The quotient must be formed while the two marks are still named. This is the analogous operation to the [Gilbreath endpoint comparison](https://github.com/eliottcassidy2000/math/blob/2d2a541afba5017d20c8f6988d9a79b331213d98/research/gilbreath-eight-million-24-fixed-counts-sharp.md), where jointly shifting two prefix counts preserves their difference but not arbitrary wall requirements. Neither calculation proves the unbounded prime cap.

~~~js
const m=x=>(x%5+5)%5;function mul(a,b){let c=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)c[i+j]+=a[i]*b[j];for(let i=8;i>=5;i--){c[i-5]+=c[i];c[i-4]+=c[i]}return c.slice(0,5).map(m)}
const Q=c=>[m(c*c-1),m(2*c),1,0,0];const tr=x=>m(-x[4]);
let R=[];for(let c=0;c<5;c++)for(let d=0;d<5;d++){let a=Q(c),b=Q(d),u=a.map((x,i)=>m(x+b[i]));if(tr(a)!==0||tr(mul(a,b))!==4)throw Error([c,d]);let inv=[1,0,0,0,0];for(let k=0;k<3123;k++)inv=mul(inv,b);if(tr(mul(a,inv))!==m(2*(d-c)))throw Error([c,d,tr(mul(a,inv))]);if(tr(mul(mul(a,b),u))!==m(1-2*(d-c)**2))throw Error([c,d]);}console.log('25 ordered pairs passed');
~~~
