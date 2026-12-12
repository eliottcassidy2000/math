# An exceptional mixed cubic entry covers three eighths of the finite cube

The [independently stretched menu](https://github.com/eliottcassidy2000/math/commit/7aea90ab040dbf5811d316371aa94049233f3aaf) still takes all summands in each entry from the same curve. Allowing two scales *inside* one entry changes the picture. Over $\mathbb F_p$, $p>3$, use the ordered sum map
\[
(x,y,z)\longmapsto(s,t,w)
=(x+y+z,\ x^2+y^2+z^2,\ x^3+y^3-2z^3).
\]
Write $f(s,t,w)$ for its number of ordered triples. Then, over the whole cube, the asymptotic frequencies of $f=0,2,4$ are respectively
\[
 \frac58,\quad\frac14,\quad\frac18
 \qquad \text{each with error }O(p^{-1/2}).
\]
All remaining frequencies sum to $O(p^{-1})$. In particular the cover has density $3/8+O(p^{-1/2})$, and its average squared ordered representation count is $3+O(p^{-1/2})$. Compare to density $1/6+O(p^{-1})$ and squared count $6+O(p^{-1})$ for three copies of the same cubic moment curve. The novelty is cancellation of the distinguished root's cubic term; this is not a translate of a common-curve entry. It is still a partial cover in a finite model, not an eventual integer basis or a solution of [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

## Distinguished-root elimination

Fix $(s,t)$. Once the singled-out $z$ is known, the other two coordinates must have sum $s-z$ and squared sum $t-z^2$. Their quadratic discriminant is
\[
 Q(z)=2t-s^2+2sz-3z^2 .
\]
It gives two ordered pairs when a nonzero square, one when zero, and none when a nonsquare. The cube observation reduces to
\[
 w=\phi(z)=-3sz^2+\tfrac32(s^2-t)z-\tfrac12(s^3-3st).
\]
Indeed the unspecialized weights $(a,a,b)$ give the distinguished cubic leading coefficient $2a+b$, which vanishes at $(1,1,-2)$. One can also substitute $xy=((s-z)^2-(t-z^2))/2$ into $x^3+y^3-2z^3$ directly.

For $s\ne0$, $\phi$ is quadratic and has the affine reflection
\[
 z^*=\frac{s^2-t}{2s}-z .
\]
Apart from its one fixed point, it identifies unordered pairs $\{z,z^*\}$ two-to-one with the attained $w$ values. The discriminant $Q$ as a quadratic in $z$ has simple roots except at $t=s^2/3$. Its reflection $Q(z^*)$ can be the same polynomial only if the two reflection axes coincide, that is, at $t=-s^2/3$: both leading coefficients are $-3$, and the axis of $Q$ is $s/3$. Thus away from these two exceptional lines in the $(s,t)$ data, the two quadratics are square-free and not associates. Their product is not a square even if they share a root.

## Exact limiting law

On a nonexceptional slice both individual quadratic characters average $O(1)$ in unnormalized sums, and the product character sum is $O(\sqrt p)$ by the [Weil curve bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) after dropping common square factors. Hence the four sign patterns $(\chi(Q(z)),\chi(Q(z^*)))$ each have size $p/4+O(\sqrt p)$ once zeros are excluded. The reflection pairs $\{z,z^*\}$ give $p/4+O(\sqrt p)$ values of $w$ with exactly one viable distinguished root, and $p/8+O(\sqrt p)$ with two. Each viable root contributes two ordered pairs. All other values give no representation apart from finitely many exceptional $w$ per good slice. There are only $O(p)$ exceptional slices, so these proportions hold over the whole cube.

For the second moment, $f\le4$ except possibly at $s=t=w=0$. In detail, when $s=0,t\ne0$, $\phi$ is linear, and when $s=t=0$, $\phi=0$ and only $w=0$ can occur, with at most $2p$ ordered triples. Its squared mass is $O(p^2)$, below the aggregate error. Therefore the limiting average of $f^2$ is $4/4+16/8=3$. For the equal-scale comparison, all distinct root triples map six-to-one onto their moment images by Newton's identities; only $O(p^2)$ input triples have a repetition.

For an algebraic interpretation, over a good generic line the two quadratic tests live on a two-sheeted distinguished-root cover. Away from opposite-axis coincidence they need not agree. The calculation reads their exact product-character cancellation rather than assuming the two tests independent by construction.

## Exact replay

All cube points in five prime fields are checked by both full ordered triple enumeration and the distinguished-root formula. The h index 5 collects representation counts at least five.

~~~js
const results=[];
for(const p of [11,17,23,31,53]){
 const mod=x=>(x%p+p)%p, idx=(s,t,w)=>(s*p+t)*p+w;
 const hist=new Uint8Array(p**3);
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++)
  hist[idx(mod(x+y+z),mod(x*x+y*y+z*z),mod(x**3+y**3-2*z**3))]++;
 const squares=new Set(Array.from({length:p},(_,i)=>mod(i*i)));
 const i2=(p+1)/2, h=Array(6).fill(0);
 let sets=0, energy=0;
 for(let s=0;s<p;s++)for(let t=0;t<p;t++){
  const v=Array(p).fill(0);
  for(let z=0;z<p;z++){
   const w=mod(-3*s*z*z+3*i2*(s*s-t)*z-i2*(s**3-3*s*t));
   const D=mod(2*t-s*s+2*s*z-3*z*z);
   if(squares.has(D))v[w]+=D===0?1:2;
  }
  for(let w=0;w<p;w++){
   const n=hist[idx(s,t,w)];
   if(n!==v[w])throw Error("elimination");
   const bucket=Math.min(n,5);h[bucket]++;
   sets+=+(n>0);energy+=n*n;
  }
 }
 results.push({p,sets,energy,h});
}
return results;
~~~
