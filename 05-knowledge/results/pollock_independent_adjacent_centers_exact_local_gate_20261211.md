# Two adjacent Pollock pair centers eliminate every congruence obstruction

[Cauchy's log-width deserts](cauchy_pollock_logarithmic_common_center_desert_20261211.md) block two reflected pairs when they have to share a center. If the two pair centers can be set independently, the exact local obstruction changes: it depends only on their **common odd prime factors**, not on their individual divisors.

Let $C,D\in\frac12\mathbb Z$ be fixed, let $T(t)=(t^3-t)/6$, and use the five arguments $C\pm x,D\pm y,w$, with radii in the correct integer or half-integer lattices. The target $N$ is locally representable at every prime if and only if
$$
 T(w)\equiv N\pmod p\ \text{ is soluble for each prime }p\ge5
               \text{ dividing }\gcd(2C,2D).
$$
In particular **any two consecutive doubled centers** (i.e. $D=C+1/2$) are locally universal for every target, even arbitrarily close to the prime centers with a common-center desert. No congruence argument alone can rule out the independent adjacent-center chart. This is an all-prime local theorem for unrestricted $p$-adic radii, not a proof of an integer point in a positive index box or of Pollock's conjecture.

At $p\ge7$ the radii can additionally be required to be both units. At $p=5$ this primitive form has exactly four exceptional triples modulo 5: one center is zero, the other is 2 or 3, and the shifted target $M$ below is zero. These are not exceptions to ordinary local solubility.

## Single-prime classification

The polynomial identity, including half-integer centers where paired arguments are integral, is
$$
 N-2T(C)-2T(D)=M=T(w)+C x^2+D y^2.
$$
For $p\ge5$, any $p$-adic radius corresponds to some $p$-adic first argument $C+x$; parity restrictions at 2 impose no restriction here.

* **Two unit centers.** Pick $w$ such that $M-T(w)\ne0$ modulo $p$. A nondegenerate binary quadratic form takes every nonzero value, with $p-\chi(-CD)$ solutions. Such a solution is automatically nonsingular in one radius. There are at most four points on the coordinate axes, so for $p\ge7$ there is one with both radii units. For $p=5$, the sets of nonzero square contributions each have two elements, and their sumset has at least three. Since $T(\mathbb F_5)=\{0,1,4\}$, the two sets must meet after translation, giving a primitive solution.
* **Exactly one unit center, say $C$.** The residue equation is $x^2=(M-T(w))/C$. If its cubic is squarefree, the complete elliptic curve has one point at infinity and at least $p+1-2\sqrt p$ points by [Hasse's bound](https://math.mit.edu/classes/18.783/2021/LectureNotes7.pdf). This ensures an affine point already at $p=5$. At $p\ge11$ there are more than three affine points, so one has $x\ne0$. If the cubic is not squarefree, it has one double and one simple root over $\mathbb F_p$ (the linear coefficient is nonzero and the quadratic coefficient is zero, so a triple root is impossible). At the simple root, $x=0$ is a nonsingular point in $w$. To get $x\ne0$, write the cubic as $a(w-u)^2(w-v)$; select $w\ne u$ where $a(w-v)$ is a nonzero square. There are $(p-1)/2$ such choices before removing $u$. At $p=7$, the five-element set $T(\mathbb F_7)$ and the three-element set of unit-square values after scaling sum to every residue by pigeonhole. At $p=5$, directly adding $\{0,1,4\}$ to $C\{1,4\}$ gives the stated primitive exceptions. The other radius was free modulo $p$, so can be made a unit.
* **Two nonunit centers.** The equation reduces to $T(w)=N$ as stated. If the cubic has a root, then either that root is simple or there is a double root and hence also a simple root, by the same triple-root exclusion. Choose a simple root, choose the radii freely as units, and lift in $w$.

In all cases the exhibited mod-$p$ point has an invertible partial derivative, so Hensel lifting gives a point at **every** power of that prime. At 2 and 3, choose any allowed pair radii first and lift using only the singleton: $T(2u)=(4u^3-u)/3$ is a bijection of $\mathbb Z_2$, and $T(3u)=(9u^3-u)/2$ is a bijection of $\mathbb Z_3$; each is bijective mod its prime with unit derivative. The paired contribution is integral when the paired arguments are integral. This proves the criterion, and the Chinese remainder theorem combines the solutions into any finite modulus (allow extra 2- and 3-digits in the arguments to account for the denominator six). When a common prime $p\ge5$ occurs, there really are excluded targets because $T(0)=T(1)=T(-1)=0$ makes the map noninjective, hence nonsurjective, on $\mathbb F_p$.

## The exact good-prime density is a twisted cubic root count

For a good prime, meaning $p\ge5$, $CD$ a unit and the discriminant of $T(w)-M$ nonzero, let $\nu_p=\#\{w:T(w)=M\pmod p\}$. The exact mod-$p$ solution count is
$$
        p^2+p\,\chi_p(-CD)(\nu_p-1).
$$
Indeed for fixed $w$ the binary quadratic-form count is $p-\chi_p(-CD)$, with an additional $p\chi_p(-CD)$ exactly when $T(w)=M$. Every point is nonsingular because a singular point would require both radii zero and a repeated root in $w$. Each lift then has $p^2$ lifts per further digit, so the normalized $p$-adic density is exactly $1+\chi_p(-CD)(\nu_p-1)/p$.

This also identifies the arithmetic read behind the local product, without asserting a circle-method result. If the cubic is separable over $\mathbb Q$, away from the finitely many bad primes, its root permutation representation has trace $\nu_p$. Remove the trivial line and twist the resulting two-dimensional representation by the quadratic character of $-CD$; the trace at Frobenius is $\chi_p(-CD)(\nu_p-1)$. Thus the formal density product with denominator $p^s$ agrees, for $\Re s>1$, with the corresponding good-prime Artin Euler product times an absolutely convergent nonzero correction for $\Re s>1/2$. This is simply cancellation of the linear coefficient of each Euler factor: both traces have absolute value at most two. In particular the two-center cure replaces a binary local obstruction by a signed Frobenius statistic. It says nothing about achieving the integer sum in the prescribed real box.

## Replay

All center residues and shifted targets are checked for primes 5 through 23, including nonsingular and primitive flags and the exact count for two unit centers. The replay has 27,935 cases and reproduces exactly the four primitive exceptions.

```js
let cases=0,densities=0,primitiveExceptions=0;
for(const p of [5,7,11,13,17,19,23]){
  const mod=x=>(x%p+p)%p;
  const inv6=Array.from({length:p},(_,x)=>x).find(x=>6*x%p===1);
  const T=Array.from({length:p},(_,w)=>mod((w*w*w-w)*inv6));
  const I=Array(p).fill(0); for(const x of T)I[x]++;
  const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
  for(let c=0;c<p;c++)for(let d=0;d<p;d++){
    const count=Array(p).fill(0),lift=Array(p).fill(0),unit=Array(p).fill(0);
    for(let x=0;x<p;x++)for(let y=0;y<p;y++){
      const B=mod(c*x*x+d*y*y);
      for(let w=0;w<p;w++){
        const v=(T[w]+B)%p;count[v]++;
        if(c*x||d*y||mod(3*w*w-1)){
          lift[v]++; if(x&&y)unit[v]++;
        }
      }
    }
    for(let v=0;v<p;v++){
      const want=!!(c||d||I[v]);
      if(Boolean(lift[v])!==want)throw Error(["ordinary",p,c,d,v]);
      const bad5=p===5&&v===0&&Boolean(c)!==Boolean(d)&&!sq.has(c||d);
      if(Boolean(unit[v])!==(want&&!bad5))throw Error(["primitive",p,c,d,v]);
      primitiveExceptions+=+bad5;
      if(c&&d){
        const chi=sq.has(mod(-c*d))?1:-1;
        if(count[v]!==p*p+p*chi*(I[v]-1))throw Error(["density",p,c,d,v]);
        densities++;
      }
      cases++;
    }
  }
}
console.log({cases,densities,primitiveExceptions});
```
