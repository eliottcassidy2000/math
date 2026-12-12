# Three translated square tests patch the cubic origin line on split primes

Consider the fixed integer weights $(1,0,-1)$:
\[
 S=\{(x+y+z,\ x^2+y^2+z^2,\ x^3-z^3):x,y,z\in\mathbb F_p\}.
\]
This is the [four-sheet zero-sum cubic entry](https://github.com/eliottcassidy2000/math/commit/c009cd73d3b02bafafabc5166305813a5eef7419). Restrict shifts to the form $(0,h,k)$, i.e. keep the first moment unchanged, and ask only for the target line $(0,0,w)$ to be covered. Then:
- On sufficiently large primes $p\equiv1\bmod3$, three nonvertical shifts cover the whole line, and two nonvertical shifts plus $o(p)$ vertical ones cannot do so.
- On primes $p\equiv2\bmod3$, $r$ nonvertical shifts and $v$ vertical shifts leave at least $p\,2^{-r}-O(r\sqrt p+r)-v$ points of that line uncovered. In particular if $v=O(\log p)$, logarithmically many nonvertical shifts are necessary.

The distinction is the sign of the leading coefficient of a quadratic square test. The result is about one target line and preserves the first moment; allowing shifts in the first moment is a different question. This is not full cube or integer coverage.

## The origin line is a square-test problem

At source $s=0$ put $u=x-z$ and $b=x+z$, so $y=-b$. Then
\[
 u^2+3b^2=2t,\qquad w=tu/2 .
\]
At $t=0$ the image is only $w=0$, with a witness. For any nonzero source $t$ and vertical shift $k$, the target $w$ has a witness exactly when
\[
 Q_{t,k}(w)=\frac{1}{3}\left(2t-\frac{4(w-k)^2}{t^2}\right)
\]
is a square, including zero. The actual menu shift reading this source line is $(0,-t,k)$. The polynomial is separable and its leading coefficient has quadratic character $\chi(-3)$, which is $+1$ in the split case and $-1$ in the nonsplit case, by the discriminant of $X^2+X+1$. Its two branch endpoints, if rational, are $k\pm\sqrt{t^3/2}$.

## Split primes: make the branch endpoints a triangle

Choose nonzero $a,b\in\mathbb F_p$ with $a^3+b^3=1$. Such points exist for sufficiently large primes by the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on the smooth projective Fermat cubic, after removing the finitely many axis and infinite points. Set $X=4a^3$ and take branch endpoint pairs
\[
 \{0,X\},\qquad \{X,4\},\qquad \{0,4\}.
\]
The corresponding source $t$ values are $2a^2,2b^2,2$, and each $k$ is the midpoint of its pair. For example the first half-gap is $2a^3$, whose square equals $(2a^2)^3/2$. The product of the three quadratics is a nonzero square scalar times the square of $w(w-X)(w-4)$, because every endpoint occurs exactly twice and all three leading scalars are squares. Away from the endpoints their three characters therefore cannot all be $-1$. At an endpoint at least one square test is zero and also supplies a witness. This yields exact coverage by three.

## Nonsplit primes: dependencies only increase the missed lower bound

Take any $r$ nonzero source $t$ values and their vertical offsets, with repeats allowed. Away from the at most $2r$ zeros, the simultaneous miss indicator is $\prod_i(1-\chi(Q_i))/2^r$. Expand. If a product of selected $Q_i$ is a scalar times a square, then its character at every nonzero point is $(-1)^{|I|}$, by the leading scalars. The sign in the expansion cancels it, so every such dependence contributes nonnegatively and cannot spoil the empty subset's main term. For other subsets, the [Weil character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives $O(r\sqrt p)$ per sum, since the degree is at most $2r$. The total error after dividing by $2^r$ is still $O(r\sqrt p)$. Restoring the exceptional zeros costs $O(r)$, and the pure vertical shifts can remove at most $v$ more points. This proves the lower bound and gives $r\ge\tfrac12\log_2 p-\log_2\log_2 p-O(1)$ when $v=O(\log p)$.

In the split case with $r\le2$, each individual quadratic is separable, so only even-cardinality subsets can give square polynomials, again contributing nonnegatively. This leaves at least $p/4-O(\sqrt p)-v$ holes, proving that three is the sharp bounded nonvertical budget on split primes. Thus the square tests do not always behave like independent translated sheets: on split primes the dependency is exactly what makes the bounded patch work, whereas on nonsplit primes the same sign rule reinforces the holes.

## Exact replay

Construct the three endpoint pairs and compare their square tests with direct cubic enumeration on seven split fields.

~~~js
const out=[];
for(const p of [31,37,43,61,73,103,109]){
 const mod=x=>(x%p+p)%p;
 const i2=(p+1)/2, i3=Array.from({length:p},(_,i)=>i).find(i=>mod(3*i)===1);
 let pair=null;
 for(let x=1;x<p&&!pair;x++)for(let y=1;y<p;y++)if(mod(x**3+y**3)===1){pair=[x,y];break;}
 if(!pair)throw Error("Fermat point");
 const [a,b]=pair,X=mod(4*a**3);
 const patches=[{t:mod(2*a*a),h:mod(i2*X)},{t:mod(2*b*b),h:mod(i2*(X+4))},{t:2,h:2}];
 const direct=new Map();
 for(const {t} of patches){
  const I=new Set();
  for(let x=0;x<p;x++)for(let z=0;z<p;z++){
   const y=mod(-x-z);
   if(mod(x*x+y*y+z*z)===t)I.add(mod(x**3-z**3));
  }direct.set(t,I);
 }
 const squares=new Set(Array.from({length:p},(_,i)=>mod(i*i)));
 for(let w=0;w<p;w++){
  const a0=patches.some(({t,h})=>direct.get(t).has(mod(w-h)));
  if(!a0)throw Error("origin line gap");
  for(const {t,h} of patches){
    const u=Array.from({length:p},(_,i)=>i).find(i=>mod(i*t)===mod(2*(w-h)));
    if(direct.get(t).has(mod(w-h))!==squares.has(mod(i3*(2*t-u*u))))throw Error("square test");
  }
 }
 out.push([p,patches]);
}
return out;
~~~
