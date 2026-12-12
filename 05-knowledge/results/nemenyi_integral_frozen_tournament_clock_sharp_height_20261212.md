# The sharp height threshold for a frozen integral tournament clock

**Proved.** For a finite palette of exact mixed readings, a frozen integral
compiler with any available rational clock plane can use coordinate height
O(H(n)) on the nth spine point whenever H is positive, nondecreasing, and

    sum over n≥1 of 1/H(n)^2 < infinity.

In a two-dimensional perpendicular quotient the criterion is necessary
for the constant zero-reading word. If the apex span is nondegenerate and
its perpendicular is two-dimensional, it is necessary even for a repeated
nonzero reading. Thus a genuine tie-free tournament already has the sharp
threshold: square-root height and √(n log n) both fail, but
√n (log n)^(1/2+ε) works for every ε>0 in the same ambient dimension.

[Cauchy's integral compiler](https://github.com/eliottcassidy2000/math/blob/e5e40b686dcbdb4dd49f3945e52513f6fb7f47bd/05-knowledge/results/cauchy_tournament_apex_unimodular_integral_dimension_20261212.md)
used a quadratic clock to absorb overlap between its nonunit clock plane
and mixed lifts. Fermat's [runner endpoint archive draw](https://github.com/eliottcassidy2000/math/commit/372a88c8c99b2777d15bf24e43ddd5a305fd49e9)
suggests distinguishing a finite open angular budget from its limiting endpoint.
A single increasing Farey sequence at a fixed denominator cutoff does not
extend to infinity. Disjoint windows at increasing cutoffs do, and a
unimodular two-vector basis makes each slot available to every letter.

## 1. Exact problem

Work in an integral symplectic lattice Λ with marked integral apex
vectors a_i of fixed Gram matrix. Set W=span_Q(a_i). Write
L(x)=(ω(a_i,x))_i. Fix a finite palette B contained in L(Λ).
At each n, after seeing b_n∈B, output x_n∈Λ with L(x_n)=b_n and
ω(x_i,x_j)>0 for every i<j. No previous coordinates are changed.
Height means the maximum absolute coordinate in any fixed integral basis;
changing that basis only changes constants. We keep all points in one
fixed positive rational projective chart.

The only assumption for the height upper bound is that W-perp contains
a rational plane E with nondegenerate restricted pairing. This holds in
Cauchy's sharp dimension. Choose integral spanning vectors u,v of E
with ω(u,v)=d>0. They need not generate a primitive sublattice. Since E
is nondegenerate, we may write any fixed integral mixed lift h_b as

    h_b = e_b + g_b,  e_b in E,  g_b in E-perp.

Both components are rational. Write e_b in the coordinates u,v and choose
a single positive integer Q with Q e_b∈Z² for all b. The allowed projected
vectors P/Q, in u,v coordinates, may be chosen from all P∈Z² congruent
to Q e_b modulo Q. Indeed x= g_b+P/Q differs from h_b by an integral
combination of u,v, so it is integral and keeps the exact mixed readings.
The chain pairing between two such points is

    ω(x_i,x_j) = ω(g_{b_i},g_{b_j}) + (d/Q²) det(P_i,P_j).

The first term is uniformly bounded by some C. It suffices to make every
ordered projected determinant exceed C Q²/d, even when the chosen
letters are entirely unpredictable.

## 2. A Farey slot accommodates every residue

Fix a reduced fraction p/q in (0,1), and write f=(q,p). There is
w=(x,y) with det(f,w)=1 and 0≤x<q: solve p x≡−1 (mod q), then set
y=(1+p x)/q. In particular both w coordinates are O(q). For every
prescribed residue vector in (Z/Q)² there are integers r,s∈[0,Q−1]
such that

    P = (M+r) f + s w

has the desired residue, since f,w are a unimodular basis. Here M is
one large fixed positive integer, chosen before reading any letters.
The first coordinate P_1 is at least Mq, both coordinates are O(q), and

    0 ≤ P_2/P_1 − p/q = s/(q P_1) ≤ Q/(M q²).

So assigning any letter to a slot perturbs its angle by only O(q^−2),
not by O(q^−1) as arbitrary coordinate rounding would. In one window
with h≤q<2h, distinct slots have separation greater than 1/(4h²).
Choose M≥32Q. The realized slope separation is then at least
1/(8h²) in slot order, no matter which residues are used. The resulting
determinant is at least M²/8. Increase M so d M²/(8Q²)>C.

To enforce all cross-window comparisons, let the usable intervals of
successive windows be increasing, with scales h_j nondecreasing and
a gap at least 1/h_j² from window j to window j+1. For any later window
the positive slope difference after perturbation is ≥1/(2h_j²).
Both denominators are at least Mh_j, giving determinant at least M²/2.
Thus the very same M works for all windows. A rational linear functional
F with F(a_i)=1 on independent marked apices, F(u)=1, F(v)=0 exists
since E∩W=0. If the apices are dependent, replace this with any rational
functional positive on all apices, when such an apex chart is given,
and preserve its restriction to W. Enlarging M makes
F(x_i)=F(g_{b_i})+P_1/Q>0. In the universal compiler of interest the
apices are independent. If there is no common positive apex functional
to begin with, the ordering and height construction still works without
the common chart assertion.

## 3. Fit infinitely many windows into a bounded sector

For an interval I⊂(0,1), uniformly in its endpoints, the number of
reduced p/q in I with h≤q<2h is

    (3/(2 ζ(2))) |I| h² + O(h log(2h)).

Indeed insert 1_{gcd(p,q)=1}=Σ_{d|p,q} μ(d). After dividing p,q by d,
fix the new denominator q' and count p' as |I|q'+O(1). Summing q'
from h/d to 2h/d gives (3/2)(h/d)²+O(h/d+1).
Sum the errors over d≤2h and extend Σμ(d)/d² with tail O(1/h).
This proves the uniform bound directly; the underlying Farey
equidistribution is classical.

For dyadic block 2^j≤n<2^(j+1), choose
h_j=floor(min(H(2^j),2^(3j/4))), dropping finitely many initial indices
if necessary. Then h_j is nondecreasing, Σ2^j/h_j² is finite by Cauchy
condensation and truncation by a convergent extra series, and the error
O(h_j log(2h_j)) is o(2^j). An interval of length A·2^j/h_j², for a
fixed sufficiently large A, therefore supplies 2^j slots for all large
j. Its length and the added gap 1/h_j² are summable. Start far enough
out that this entire tail fits, for example, in (1/2,3/4).
The finite prefix can be given a single window in (1/8,1/4) with
arbitrarily many slots. If its scale exceeds some early tail scales,
the absolute gap between prefix and tail, rather than scale
monotonicity, supplies the same determinant bound once those scales
are ≥4. Constants can absorb the finite prefix. Within each window put
the slots in increasing order, and use the current letter to choose its
residue at the current slot. The basis and all slots are independent of
the word. The height is O(h_j)≤O(H(n)) throughout block j.

## 4. Why a two-dimensional clock has no better uniform bound

Use the zero-reading word. Then all x_i lie in K=W-perp and the pairings
are those of the quotient of K by its radical. Suppose this quotient
has dimension two. It is a rational plane, so the images of integral
points have rational coordinates with bounded common denominator in
any fixed rational frame. Every nonzero coordinate determinant therefore
has magnitude ≥c>0. The projected heights are O(H(n)) if the original
ones are.

Choose oriented Euclidean angular coordinates in this plane. Since
every later point pairs positively with the first, their rays lie in
an open semicircle, and since every ordered pair is positive their
arguments increase strictly in that semicircle. The sum of successive
angle gaps is finite. Yet the ith gap is at least
c'/(H(i)H(i+1))≥c'/H(i+1)^2, using the determinant identity and
sin t≤t. This proves necessity. For a nondegenerate apex space with a
two-dimensional perpendicular, on a constant nonzero reading b all
points have the same W-component. That component has zero pairing with
itself and is orthogonal to the perpendicular, leaving exactly the same
determinant argument. For instance the two apices with A=[[0,6],[-6,0]]
use four dimensions and any repeated mixed letter with nonzero
coordinates gives a literal tournament instance.

The result distinguishes finite ordered windows from an infinite
endpoint, and uses congruence to retain all mixed readings. It does not
assert the same lower bound for perpendicular rank four or higher, or
any absolute-shtuka construction.

## 5. Replay in a nonunit plane

The code below uses the integral apex embedding a=e1, b=d f1+e2
and clock u=e2, v=e1+d f2. A reading (a,b) has projected congruence
(-a,b) mod d. Four literal windows produced 58, 80, 80, 80 common slots.
For d=2,6,11 the replay checked 14,304 mixed entries,
57,024 adjacent slot comparisons across every pair of listed letters, and
132,759 all-position comparisons for representative words.
The all-order threshold is from the proof, not a finite extrapolation.

```js
console.log((function() {
const eg=(a,b)=>{if(!b)return [a,1,0];const [d,x,y]=eg(b,a%b);return [d,y,x-Math.floor(a/b)*y];};
const mod=(x,d)=>((x%d)+d)%d;
const omega=(a,b)=>a[0]*b[1]-a[1]*b[0]+a[2]*b[3]-a[3]*b[2];
const ranges=[[32,3,16],[64,21,31],[128,40,49],[256,66,71]];
const starts=ranges.map(([H,L,R])=>{
 const c=[];
 for(let q=H;q<2*H;q++)for(let p=0;p<q;p++)
   if(L*q<=256*p&&256*p<=R*q&&eg(q,p)[0]===1)c.push([q,p]);
 c.sort(([q,p],[r,s])=>p*r-s*q);
 return c.slice(0,80);
});
let mixed=0, consecutive=0, ordered=0;
for(const d of [2,6,11]){
 const A=[1,0,0,0], B=[0,d,1,0],M=64*d;
 const alphabet=[[0,0],[1,0],[-2,1],[0,1],[3,-4],[4,3],[-d-1,1-d],[2*d+1,d-1]];
 const pack=starts.flat().map(([q,p])=>alphabet.map(([a,b])=>{
   const [,y0,minusX0]=eg(q,p), x=mod(-minusX0,q),y=(1+p*x)/q;
   if(q*y-p*x!==1)throw Error("Bezout");
   const r=mod(-y*a-x*b,d), s=mod(p*a+q*b,d);
   const P=(M+r)*q+s*x, Q=(M+r)*p+s*y;
   const u=(P+a)/d,v=(Q-b)/d;
   const V=[v,a,u,b+d*v];
   if(!V.every(Number.isSafeInteger)||omega(A,V)!==a||omega(B,V)!==b)throw Error("read");
   mixed+=2;return V;
 }));
 for(let i=1;i<pack.length;i++)for(const X of pack[i-1])for(const Y of pack[i]) {
   if(omega(X,Y)<=0)throw Error("packet order");
   consecutive++;
 }
 const word=pack.map((P,i)=>P[(i*i+5*i+3)%P.length]);
 for(let i=0;i<word.length;i++)for(let j=i+1;j<word.length;j++){
   if(omega(word[i],word[j])<=0)throw Error("nonlocal order");
   ordered++;
 }
}
return {slots:starts.map(s=>s.length),mixed,consecutive,ordered};
})());
```
