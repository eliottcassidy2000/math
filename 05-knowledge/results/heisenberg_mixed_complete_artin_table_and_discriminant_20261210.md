# Complete conductors of a mixed Heisenberg lift

2026-12-10. The [nonlinear tame-orbit calculation](https://github.com/eliottcassidy2000/math/commit/fe94c41eafc311e6ea2538aca91b33b686fe9873) gives the center-sensitive part of the Artin conductor table. The center-trivial part can also be read explicitly, even when the marked Laurent pair has a leading-pole cancellation or an unramified combination. The regular discriminant depends on the three breaks and the inertia index, not on the individual tame orbit lengths.

## Horizontal lines and the Artin table

Let \(L/F\) have split mixed group \(U_3(\mathbb F_p)\rtimes C_e\) as in the cited note, and \(K\) be the intermediate tame chart of degree \(e\). Take odd \(p\) and at least one ramified horizontal character. Choose a tame eigenbasis of the two-dimensional \(\mathbb F_p\)-space of horizontal Artin–Schreier classes adapted to its break filtration. This is possible because the tame action is split diagonal and prime to \(p\), and the space of characters of break at most any given level is stable. Thus when two input marks have the same leading pole one must first account for any \(\mathbb F_p\)-linear cancellation. Write \(0\le b_1\le b_2\) for the resulting upstairs horizontal breaks (0 means unramified) and \(h_1,h_2\) for the eigenvalue orders. For nonempty support \(J\subseteq\{1,2\}\), put
\[
 d_J=\operatorname{lcm}(h_j:j\in J),\qquad w_J=\max(b_j:j\in J).
\]
For each support with \(w_J>0\), the center-trivial table contains
\[
 \frac{(p-1)^{|J|}e}{d_J^2}\text{ irreducibles of degree }d_J,\qquad
 \mathrm{Sw}=d_Jw_J/e,\qquad \mathrm{Art}=d_J(1+w_J/e).
\]
If \(z\) is the number of zero \(b_j\)'s, the remainder is \(p^z\) degree-one irreducibles of conductor zero and \((e-1)p^z\) of conductor one. Both have Swan zero; these counts include the zero wild character.

Indeed a center-trivial representation factors through the mixed abelian-wild quotient. There are \((p-1)^{|J|}\) wild characters with support \(J\), each in a tame orbit of length \(d_J\); each orbit gives \(e/d_J\) extensions over its cyclic stabilizer followed by induction. With positive break, all orbit members have the same break upstairs, so the induced representation has zero invariants at inertia and at positive levels through \(w_J/e\). At break zero the wild character is unramified and its tame orbit is a singleton: the residue Galois quotient is abelian. Exactly one of its \(e\) extensions factors through \(G/I\), since inertia maps onto \(C_e\) and \(U_3\) surjects onto \(G/I\); all other extensions are nontrivially tame. The size of \(G/I\) is \(p^z\) because the wild center lies in inertia and the unramified horizontal character space has dimension \(z\).

The positive horizontal Swan value is integral: a maximal-break line in \(J\) has eigenvalue of order \(e/\gcd(e,w_J)\), by its leading reduced Laurent pole (inverting the action convention does not affect the order). Hence \(e\mid d_Jw_J\).

## Regular discriminant and recovery

Write \(B>0\) for the upstairs top break and \(h\) for the tame action order on the center. Append the nonlinear table: \((p-1)e/h^2\) representations of degree \(hp\), Swan \(hpB/e\), Artin \(hp(1+B/e)\). The discriminant exponent over the **base** is
\[
 \boxed{\quad v_F(\operatorname{Disc}(L/F))
   =e p^3-p^z+(p-1)(b_1+p b_2+p^2B).\quad}
\]
Sum Artin conductors with multiplicity equal to dimension, as appropriate for the regular representation. Its tame codimension is \(|G|-|G/I|\). A horizontal orbit of length \(d\) and break \(w\) has Swan sum, weighted by degree, \((e/d)d(dw/e)=dw\), exactly the sum of upstairs breaks of its wild members. The total horizontal sum is \((p-1)b_1+p(p-1)b_2\). The nonlinear sum is \((p-1)p^2 B\) because the factors of \(e,h\) cancel. In the non-totally-ramified case the different exponent in the top field is the displayed exponent divided by the residue degree \(p^z\).

For given \(p,e\), the joint multiset of degrees and conductors recovers \(b_1,b_2,B\). The center-trivial degrees divide \(p-1\), while the nonlinear degrees are at least \(p\), so the nonlinear break is \(e\,\mathrm{Sw}/\dim\). At each horizontal break \(e\,\mathrm{Sw}/\dim\), weight a degree-\(d\) entry by \(d^2/e\). This converts the \(e/d\) descended representations back into \(d\) wild characters, recovering the two filtration stages, including any unramified direction. It does not recover Laurent coefficients or a marked extension.

For \(p=7,e=6\) and horizontal breaks 1 and 2, there are six degree-one entries (one unramified), one degree-six entry of Artin 7, four degree-three entries of Artin 4, and six further degree-six entries of Artin 8. There are nine degree-14 entries of Artin 19 at \(B=15/7\); the discriminant exponent is 2777. For a nonzero constant horizontal class and a ramified pole at 1 with \(p=5,e=4\), the minimum is \(B=1,z=1\) and there is one degree-20 entry of Artin 25. There are five degree-four entries of Artin 5 and fifteen tame degree-one entries with conductor 1. The discriminant exponent is 615 and the top different exponent is 123.

## Orbit replay

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const pow=(a,k,p)=>{let b=1;while(k--)b=b*a%p;return b;};
function order(a,p){let r=1,b=a;while(b!==1){b=b*a%p;r++;}return r;}
for(const p of [3,5,7,11,13,17,19,23,29,31]){
 for(let e=1;e<p;e++)if((p-1)%e===0){
  let g=1;while(order(g,p)!==e)g++;
  for(let r=0;r<e;r++)for(let s=0;s<e;s++){
   const a=pow(g,r,p),b=pow(g,s,p),got=[0,0,0,0],seen=new Set();
   for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(!seen.has(p*x+y)){
    let u=x,v=y,d=0;
    do{seen.add(p*u+v);d++;u=u*a%p;v=v*b%p;}while(u!==x||v!==y);
    got[(x?1:0)+(y?2:0)]+=e/d;
   }
   const h=order(a,p),k=order(b,p),j=lcm(h,k),z=p-1;
   if(got.join()!==[e,z*e/h**2,z*e/k**2,z*z*e/j**2].join())throw Error("orbit");
  }
 }
}
if(5+6*7+4*3*4+6*6*8+9*14*19!==2777)throw Error("ramified");
if(15+5*4*5+20*25!==615)throw Error("unramified");
~~~
