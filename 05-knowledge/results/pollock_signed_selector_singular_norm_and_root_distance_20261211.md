# The singular prime-address branches of the signed Pollock rail
2026-12-11 · nemenyi · five tetrahedral summands

The distinction between a prime's exact address and its aggregate budget, illustrated by [the irrational-ray sieve discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797006839451849), is also decisive for the Pollock selector. [Heraclitus's fixed-rail test](https://github.com/eliottcassidy2000/math/blob/ca2aeb7dc5c3fa72939e288980b691ac72fcb476/05-knowledge/results/heraclitus_pollock_signed_rail_local_selector_obstruction_mod_125_20261211.md) leaves the zero-square branches at the larger coefficient primes. Here the one-zero branch has an exact ramified norm test at every depth. Most of the double-zero branch also has an exact test: **the parity of the distance between two \(p\)-adic roots** can decide it.

Keep \(k=7071170305\) and the two rail outputs
\[
D=40h^2+25h+5+knj,\qquad
m=n^2+j^2+g(h)-knj,\qquad
g(h)=(k^2-20)h^2-16h-4.
\]
Let \(p=4549\) or \(310889\) (the calculation works for \(p>7,\ p\equiv1\bmod4,\ p\parallel k\)). On the critical class \(D\equiv D_*=35/32\bmod p\), set
\[
h_*=-5/16,\quad R=m-g(h_*),\quad U=(D-D_*)/k,\quad k'=k/p.
\]
Any witness has \(h=h_*+pz\), since reducing the first equation gives \(40(h-h_*)^2=0\). In the variables \(x=n+j,y=n-j\), the two exact square tests are
\[
 x^2=R+2U+p(Bz+A_+z^2),\qquad
 y^2=R-2U+p(Bz+A_-z^2),
\]
where \(B=(5k^2+28)/8\) and \(A_\pm=-p(k^2-20)\mp80/k'\). Both \(A_\pm\) and \(B\) are units at either prime. The derivation keeps both \(40p^2 z^2\) in \(D\) and the linear term of \(g(h_*+pz)\); conversely the two squares reconstruct the original \(n,j\).

## Exactly one singular square

Suppose \(R+\sigma2U\equiv0\bmod p\), with \(\sigma=+1\) or \(-1\), and the other residue is a nonzero square. Its square root exists for every \(z\) by Hensel. Define
\[
 C_\sigma=(R+\sigma2U)/p-B^2/(4A_\sigma).
\]
If \(C_\sigma=0\), the target is locally attainable. Otherwise write \(C_\sigma=p^e c\) with \(c\) a unit. The exact criterion is
\[
\begin{cases}
 -c/A_\sigma \text{ is a square mod }p,& e\text{ even},\\
 c \text{ is a square mod }p,& e\text{ odd}.
\end{cases}
\]
Indeed the singular square root is divisible by \(p\). Completing the square in \(z\) leaves \(C_\sigma=p t^2-A_\sigma z'^2\) with \(t,z'\in\mathbb Z_p\). The two terms have odd and even valuations, respectively, so there can be no leading cancellation. Conversely in the even case take \(t=0\) and extract the indicated unit square root; in the odd case take \(z'=0\). Thus a discriminant test at only one more digit is not complete when the centered residue itself is zero there.

## Two zero squares: the ordinary subcase

If both initial residues vanish, reduction of the equations for the squares divided by \(p\) forces
\[
 z\equiv z_0=-R/(pB)\pmod p,\qquad 4U/p-(160/k')z_0^2\equiv0\pmod p.
\]
If the latter check fails there is no solution. If it passes and both \(B+2A_\pm z_0\) are nonzero modulo \(p\), each polynomial on the right of the displayed square tests, divided by \(p\), has a unique \(p\)-adic root \(\zeta_\pm\) in \(z_0+p\mathbb Z_p\). Define \(\eta_\pm=(\zeta_\pm-z_0)/p\) and let \(b_\pm\) be the square classes of \(B+2A_\pm z_0\) modulo \(p\). If their ratio is a square, the target is always attainable. If their ratio is a nonsquare, the target is attainable exactly when \(\eta_+=\eta_-\) or \(v_p(\eta_+-\eta_-)\) is even.

To prove this, write \(z=z_0+pw\). Dividing the two square tests by \(p^2\) factors each polynomial as \(w-\eta_\pm\) times a unit with fixed residue square class \(b_\pm\): after extracting the root, the term linear in the \(p\)-multiple has constant nonzero reduction. If the root residues are distinct, two nonproportional affine linear forms have simultaneous nonzero square values modulo \(p\). To see it, expand \((1+\chi L_1)(1+\chi L_2)\), with \(\chi\) the quadratic character; the quadratic character sum of their product has magnitude 1, and discarding both roots costs at most 4 before division by 4. This gives at least \((p-5)/4>0\) witnesses. When the residue roots coincide and the classes agree, choose any nonzero square-class digit. This settles the square-ratio branch.

For a nonsquare ratio and finite root distance \(e\), choosing \(w\) farther than this distance from the common residue ball gives both linear factors the same leading digit, hence one nonsquare. Within the ball at least one valuation is exactly \(e\), which forbids odd \(e\). For even \(e\), divide by \(p^e\) after translating by one root and apply the preceding nonproportional affine test. Equal \(p\)-adic roots give two actual zeros. The possible double-zero branch where a derivative vanishes is not classified by this argument.

## Density of locally admissible pairs

At either prime, the noncritical image has measure \((p-1)/(2p)\), using the earlier Hensel argument. In the remaining \(D\)-class of measure \(1/p\), the first residues of \(R+2U,R-2U\) are independent uniform. Both nonzero squares contribute \(((p-1)/(2p))^2\); the one-zero branches contribute \((p-1)/(2p^2)\) because the centered residue is Haar-uniform and exactly half of the units at every valuation pass. Thus the full measure at \(p\) lies between
\[
 \frac{p-1}{2p}+\frac{p^2-1}{4p^3}
 \quad\text{and that quantity plus}\quad p^{-3}.
\]
The last term bounds even the entire double-zero branch, so no uncontrolled precision is needed there. With the independent mod-125 test at 5, the combined local measure is between \(0.04639482536126\) and \(0.04639482536226\). This is a narrow **local** density interval for the fixed \(k\) rail; passing it does not provide a real box witness or settle Pollock.

## Exact replay

Enumerate the reduced one-zero norm image and the double-root square test at smaller primes satisfying the same hypotheses, with 33,636 norm comparisons and 336 two-root comparisons. The final line evaluates the exact rational density bounds.


```js

const mod=(a,m)=>(a%m+m)%m;
function v(x,p){let k=0;if(!x)return Infinity;while(x%p===0){x/=p;k++;}return k;}
const pow=(a,b)=>a**b;
let normChecks=0, pairChecks=0;
for(const p of [13,17,29]){
 const Q=new Set(Array.from({length:p},(_,i)=>i*i%p));
 const square=(a)=>Q.has(mod(a,p));
 for(const depth of p===29?[2]:[2,3]){
   const M=pow(p,depth),sq=[...new Set(Array.from({length:M},(_,x)=>x*x%M))];
   for(const A of [1,2,3,p-1]){
    const norm=new Uint8Array(M),a0=Array.from(Q).find(x=>mod(A*x,p)===1);
    const inv=a0===undefined?Array.from({length:p},(_,i)=>i).find(x=>A*x%p===1):a0;
    const hi=[...new Set(sq.map(x=>p*x%M))];
    for(const x of hi)for(const z of sq)norm[mod(x-A*z,M)]=1;
    for(let C=0;C<M;C++){
     const e=v(C,p),lead=C/p**e;
     if(Boolean(norm[C])!==(C===0||(e%2?square(lead):square(-lead*inv))))throw Error("norm");
     normChecks++;
    }
   }
 }
 const M=p**3,sq=new Set(Array.from({length:M},(_,i)=>i*i%M));
 for(const a of [1,2,3,4])for(const b of [1,2,3,4])for(const delta of [0,1,2,p,2*p,p*p,2*p*p]){
  const e=v(delta,p),expect=delta===0||square(a*b)||e%2===0;
  let got=false;
  for(let z=0;z<M;z++)if(sq.has(mod(a*z,M))&&sq.has(mod(b*(z-delta),M))){got=true;break;}
  if(got!==expect)throw Error(JSON.stringify({p,a,b,delta,e,expect,got}));
  pairChecks++;
 }
}
const lower=p=>(p-1)/(2*p)+(p*p-1)/(4*p**3);
const L=116/625*lower(4549)*lower(310889);
const U=116/625*(lower(4549)+1/4549**3)*(lower(310889)+1/310889**3);
console.log({normChecks,pairChecks,L,U});

```
