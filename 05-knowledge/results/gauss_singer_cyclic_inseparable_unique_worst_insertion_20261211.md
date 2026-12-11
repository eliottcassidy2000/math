# The unique hardest cyclic Singer insertion in characteristic two

Let q=2^m. In the cyclic Singer chart with q+1 points, there is a unique outside point whose insertion needs the most deletions to preserve the cyclic Sidon property. It is the only insertion whose quadratic collision map is inseparable. If that map has C_odd odd permutation cycles, the exact deletion cost is

    (q+1+C_odd)/2.

All cycle lengths and counts follow from divisors of 3m below. This is for the cyclic group, not its unwrapping as an integer interval, and not a solution of Erdős #44.

## 1. The exceptional insertion and its orbit clock

Use [Euler's quadratic collision coordinates](https://app.slack.com/archives/C0CR5PHT4LR/p1796982311865969). The chart points are projective classes of θ−t for t in P¹(F_q) (infinity represents 1), where θ has irreducible cubic f=X³+A X²+B X+C. Every outside point is uniquely represented by δ(θ) for δ=X²+vX+w. The center of a collision with endpoint a is F(a)=a−f(a)/δ(a). In homogeneous coordinates the numerator and denominator are the quadratics

    A X²+(B+w)XZ+C Z²,   X²+vXZ+w Z².

There is no common zero, because a finite common zero would also be a root of f and δ, and the denominator is nonzero at infinity. The ratio has derivative zero exactly for v=0 and w=B: both numerator and denominator then involve only squares, and conversely a coprime presentation of an inseparable map must have that form. Thus δ*=X²+B is the unique inseparable insertion.

Over F_(q³), take a projective coordinate h sending the three fixed points (roots of f) to 0, 1, ∞. The conjugate h F h⁻¹ is the squaring map: a degree-two inseparable map is a Möbius transform of squaring, and fixing these three points determines the transform. Rational points in the original coordinate become points z with z^q=τ(z), where τ=h^(q)h⁻¹ is one of the two order-three Möbius permutations of 0,1,∞. Thus F is a permutation of rational points, and its order there divides 3m.

For any positive r, set g=gcd(r,m). The exact number fixed by F^r is

    2^g+1  if 3 divides r/g;
    2      if 3 does not divide r/g and r,m are both even;
    0      otherwise.

Indeed z lies in P¹(F_(2^r)) and must satisfy z^(2^m)=τ(z). If 3 does not divide r/g, iteration forces τ(z)=z. Its two fixed points are the primitive cube roots in F₄, and they qualify exactly when both exponents are even. Otherwise choose j with j(m/g)≡1 mod r/g. On F_(2^r) the condition is equivalent to z^(2^g)=τ^j(z): the converse follows by taking the (m/g)-th iterate, since jm/g≡1 mod 3. Here τ^j is nonidentity. Clearing its denominator gives a degree-(2^g+1) polynomial with simple roots (the Frobenius term has derivative zero and the Möbius term does not). Each root lies in F_(2^r) by iterating r/g times. Infinity is not a root. This proves the count without counting points in F_(q³).

Writing m=3^a u with gcd(3,u)=1, there is one exceptional 2-cycle if m is even. All other cycle lengths are 3^(a+1)d with d|u, with exact number

    [sum over e|d of μ(d/e) (2^(3^a e)+1−2·1[e even])] / [3^(a+1)d].

This is Möbius inversion after removing the exceptional two points. In particular, if m is a power of two, the sole odd cycle has length three and the deletion cost is q/2+1.

## 2. Why this permutation gives the largest deletion cost

The base chart is Sidon: equality of two projective products of chart points implies equality of their degree-at-most-two polynomial factors up to scalar, since f has degree three. With outside point x, the only new equalities are a+b=x+c or a+b=2x. In the first equation the two endpoints have the same image under F, so in the inseparable permutation case the endpoints coincide. Conversely each a gives 2a=x+F(a). This converse also follows because the degree-two remainder of δ(T)(T−F(a)) modulo f has a repeated root at a; the projective statement includes infinity. The rational fixed-point set is empty, so the deletion problem is to cover the edges of the permutation cycles. The cost per cycle is the ceiling of half its length (also true of the 2-cycle, which gives one undirected edge). Each vertex belongs to some minimum cover of its cycle. The possible additional equation a+b=2x is unique by Sidon, so forcing one of its endpoints costs nothing extra.

For a separable quadratic F there is exactly one rational singleton fiber in characteristic two: the linear coefficient of the binary quadratic fiber vanishes for exactly one projective output. This gives a double rational root by perfection. All other rational nonempty fibers have two points. Thus the image contains E=q/2+1 vertices, each giving one collision constraint of the first kind. In the functional graph on that image there are no fixed points, and indegree is at most two. A shared old point between two such constraints permits one deletion to satisfy both. In any maximal matching, each unmatched vertex sends its outgoing edge to a matched endpoint. Each matched pair has four incoming places at most, of which at least one is occupied by the pair itself. Therefore E≤5ν for the size ν of that matching. Cover each matched pair together, each remaining constraint singly, and allow one additional deletion for a+b=2x. The cost is at most E−ceil(E/5)+1. For q≥16 this is strictly below E, while the inseparable cost is at least E.

For q=2,4,8 the exhaustive cyclic deletion costs are respectively 2,3,5 at the inseparable insertion and at most 1,2,4 at every separable insertion. The small exhaustive replay below checks every irreducible cubic and every insertion in those three fields.

## Exact replay

The first check uses 110 irreducible cubics from q=2 through 2^10 and independently evaluates the permutation, fixed points of iterates, and, for q≤32, the cubic-field product collisions. The second checks the full minimum deletion against all old-point subsets for all 11,080 insertions at q=2,4,8.

~~~js
function replay(m,mod,cap=12) {
 const q=1<<m, inf=q;
 function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&q)a^=mod;}return x;}
 function power(a,k){let x=1;while(k){if(k&1)x=mul(x,a);a=mul(a,a);k>>=1;}return x;}
 for(let a=1;a<q;a++)if(power(a,q-1)!==1)throw Error('bad field polynomial');
 const div=(a,b)=>mul(a,power(b,q-2));
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let checks=0;
 for(let A=0;A<q&&checks<cap;A++)for(let B=0;B<q&&checks<cap;B++)for(let C=1;C<q&&checks<cap;C++){
   const ev=x=>mul(mul(x,x),x)^mul(A,mul(x,x))^mul(B,x)^C;
   if(Array.from({length:q},(_,i)=>i).some(a=>!ev(a)))continue;
   const F=Array.from({length:q+1},(_,a)=>a===inf?A:(mul(a,a)^B)?div(mul(A,mul(a,a))^C,mul(a,a)^B):inf);
   if(new Set(F).size!==q+1)throw Error("not a permutation");
   const used=new Set, cycles=[];
   for(let a=0;a<=q;a++)if(!used.has(a)){let k=0,b=a;do{used.add(b);b=F[b];k++}while(b!==a);cycles.push(k);}
   for(let r=1;r<=3*m;r++){
      const g=gcd(r,m), expected=(r/g)%3===0?(1<<g)+1:(m%2===0&&r%2===0?2:0);
      if(cycles.reduce((s,j)=>s+(r%j===0?j:0),0)!==expected)throw Error("clock count");
   }
   if(m<=5){
    function M(a,b){const c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]^=mul(a[i],b[j]);
      for(let i=4;i>=3;i--)for(const [k,v] of [[1,A],[2,B],[3,C]])c[i-k]^=mul(c[i],v);return c.slice(0,3);}
    function key(a){let p=a.find(x=>x);return a.map(x=>div(x,p)).join(",");}
    const points=Array.from({length:q+1},(_,a)=>a===inf?[1,0,0]:[a,1,0]), P=points.map(key), dx=[B,0,1];
    const rhs=new Map(points.map((x,a)=>[key(M(dx,x)),a])), square=key(M(dx,dx));
    const S=[];
    for(let a=0;a<=q;a++)for(let b=a;b<=q;b++){const v=key(M(points[a],points[b]));
      if(rhs.has(v)&&(a!==b||rhs.get(v)!==F[a]))throw Error("not the asserted doubled collision");
      if(v===square)S.push([a,b]);
    }
    if(F.some((c,a)=>key(M(points[a],points[a]))!==key(M(dx,points[c]))))throw Error("missing equation");
    if(S.length>1||S.some(([a,b])=>a===b))throw Error("extra equation");
   }
   checks++;
 }
 return checks;
}
let total=0;
for(const [m,p] of [[1,3],[2,7],[3,11],[4,19],[5,37],[6,67],[7,131],[8,283],[9,529],[10,1033]]){
  total+=replay(m,p);
}
if(total!==110)throw Error('bad cubic count');

function small(m,mod){ const q=1<<m, inf=q;
 function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&q)a^=mod;}return x;}
 function power(a,k){let x=1;while(k){if(k&1)x=mul(x,a);a=mul(a,a);k>>=1;}return x;}
 for(let a=1;a<q;a++)if(power(a,q-1)!==1)throw Error('bad field polynomial');
 const div=(a,b)=>mul(a,power(b,q-2));
 const gcd=(a,b)=>b?gcd(b,a%b):a;

 const stats=new Map();
 for(let A=0;A<q;A++)for(let B=0;B<q;B++)for(let C=1;C<q;C++){
 const ev=x=>mul(mul(x,x),x)^mul(A,mul(x,x))^mul(B,x)^C;
 if(Array.from({length:q},(_,i)=>i).some(a=>!ev(a)))continue;
 function M(a,b){const c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]^=mul(a[i],b[j]);
 for(let i=4;i>=3;i--)for(const [k,v] of [[1,A],[2,B],[3,C]])c[i-k]^=mul(c[i],v);return c.slice(0,3);}
 function key(a){return a.map(x=>div(x,a.find(x=>x))).join(",");}
 const P=Array.from({length:q+1},(_,a)=>a===inf?[1,0,0]:[a,1,0]), pairs=[];
 for(let a=0;a<=q;a++)for(let b=a;b<=q;b++)pairs.push([key(M(P[a],P[b])),(1<<a)|(1<<b)]);
 let sep=-1,nsep=0,ins=-1;
 for(let v=0;v<q;v++)for(let w=0;w<q;w++){const d=[w,v,1],rhs=new Map(P.map((t,c)=>[key(M(d,t)),1<<c])),z=key(M(d,d));const edges=pairs.flatMap(([k,b])=>rhs.has(k)?[b|rhs.get(k)]:k===z?[b]:[]);
 let t=q+1;
 for(let mask=0;mask<1<<(q+1);mask++){const sz=mask.toString(2).replace(/0/g,'').length;if(sz<t&&edges.every(e=>e&mask))t=sz;}
 if(v===0&&w===B)ins=t;else if(t>sep){sep=t;nsep=1;}else if(t===sep)nsep++;
 }
 const k=[ins,sep,nsep].join(",");stats.set(k,(stats.get(k)||0)+1);
 }return [...stats];}
const smallExpected=[[["2,1,3",2]],[["3,2,15",20]],[["5,4,9",168]]];
const got=[small(1,3),small(2,7),small(3,11)];
if(JSON.stringify(got)!==JSON.stringify(smallExpected))throw Error("small deletion census");
~~~
