# A graded weight-one calibration for every cyclic quotient surface

[Euler's exact weight-one length](https://app.slack.com/archives/C0CR5PHT4LR/p1796960718295439) and [Fermat's calibration](https://github.com/eliottcassidy2000/math/commit/a2dd270707bf5dc27668d1894ceea924863c5639) determine the ungraded prefactor. Here is the actual module at that calibration: for every cyclic quotient surface and nonzero weight a, the ordinary tensor kernel T(a,1) and every positive Tor_i(M_a,M_1) are direct sums of shifted residue fields. Their bigraded Hilbert polynomials are explicit in the same labeled staircase transfer. This also gives the corresponding calibration for partner M_q by switching the two coordinates. No analytic Habiro identification is made.

Write u=q^(-1) mod d as a positive residue. The minimal generators of M_a are g_i=(x_i,y_i) in increasing x and decreasing y, and M_1 has generators (1,0),(0,u). Then
~~~
 T(a,1) = direct sum, over noninitial i, of k placed at (x_i,y_i+u).
~~~
All degrees in this display are distinct and pairwise incomparable coordinatewise; hence multiplication by every nonconstant invariant monomial is zero. Checking the formula on all coprime quotient types through d=24 gave 2,735 exact weight cases.

## Two-column derivation, including other two-generator weights

More generally, take any weight b whose two minimal generators are (b,0),(0,v), where v=q^(-1)b mod d. For each integer U, let j be the last g-index with x_j<=U, and k the last with x_k<=U-b. If either does not exist there is no kernel. Otherwise the bidegree (U,V) has one-dimensional kernel precisely when it has weight a+b and
~~~
 max(y_j+v,y_k) <= V < y_k+v.
~~~
Indeed the two columns of Nemenyi's degree graph are both nonempty exactly above the lower bound. They connect exactly when a row eligible for the narrower horizontal cutoff can meet the stricter vertical constraint, i.e. V>=y_k+v. In all other cases there is no kernel. If b=1 the cutoffs differ only at U=x_i, and then k=i-1. Every successive drop y_(i-1)-y_i is <=u: if the previous height is at least u, one horizontal increment already makes a drop by u; if it is below u every drop is smaller. The lower endpoint is therefore y_i+u, which has the required residue. As the interval length is at most u<d, this is the only point in the residue class.

## Exact positive-degree polynomials and the marked staircase

Let B(X,Y)_{a,c} be the sum of X^l Y^m over adjacent-syzygy edges from a to c with coordinatewise-maximum label (l,m). This is the same matrix in the [graded chain](https://app.slack.com/archives/C0CR5PHT4LR/p1796960697359819). For each successor c write h_y(c)=q^(-1)(d-c) mod d as a positive residue and f_c=Y^(u-h_y(c)); other vector coordinates can be zero. Since the label of the i-th edge is (x_i,y_(i-1)), the degree (x_i,y_i+u) is its edge label plus (0,u-h_y(c)). All exponents in f are nonnegative. Thus
~~~
 Hilb T(a,1)            = (B f)_a ,
 Hilb Tor_i(M_a,M_1)    = (B^(i+1) f)_a , i>=1.
~~~
Dimension shifting follows [Nemenyi's decomposition](https://github.com/eliottcassidy2000/math/commit/4e29e5060c3c692ba26461cd23106196d7bb82ae) as actual bigraded modules, not just an equality of lengths. Each path terminates in the above simple residue-field summand, proving the module claim. In particular the degree-zero calibration alone recovers the entire labeled staircase: subtract (0,u) from its degree list and put the known initial generator back. Contrast with a bare ungraded calibration, which sees only the number of steps.

~~~js
let n=0;const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let d=2;d<=24;d++)for(let q=1;q<d;q++){
 if(gcd(d,q)!==1)continue;
 let v=1;while(q*v%d!==1)v++;
 for(let a=1;a<d;a++){
  let G=[],lo=d;
  for(let x=0;x<d;x++){
   const y=((v*(a-x)%d)+d)%d;if(y<lo){G.push([x,y]);lo=y;}
  }
  const key=(x,y)=>x*1000+y;
  let E=new Set(G.slice(1).map(([x,y])=>key(x,y+v))),O=new Set;
  for(let U=0;U<2*d;U++)for(let V=0;V<2*d;V++){
   if((U+q*V-a-1)%d)continue;
   let f=false,g=false,common=false;
   for(const [x,y] of G){
    const l=x<=U&&y+v<=V,h=x+1<=U&&y<=V;
    f||=l;g||=h;common||=l&&h;
   }
   if(f&&g&&!common)O.add(key(U,V));
  }
  if(E.size!==O.size||[...E].some(x=>!O.has(x)))throw Error([d,q,a]);
  n++;
 }
}
if(n!==2735)throw Error(n);
~~~
