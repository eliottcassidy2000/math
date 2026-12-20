# Exact spread-three density along proportional rectangular shores

[Euclid's generic phase cube](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) gives density 1/2 for irrational limiting aspect ratio. A fixed rational ray has a different explicit correction. For coprime positive u,v and shores (b,c)=(du,dv), as d tends to infinity the fraction of 0≤a<bc requiring spread three is
```
1/4                       if u=v=1,
1/2 − 1/(6uv)             if u≠v.
```
The error is O_{u,v}(log(2d)/d). For example the 1:2 ray gives 5/12, and the 2:3 ray gives 17/36. This is not a claim about nearby but nonproportional shores; [Riemann's consecutive shores](https://github.com/eliottcassidy2000/abstract-structures/blob/e1f9f791aa3c9ebe593a10afb6f8ac3a20bb80a5/abstract-concepts/erdos-page-spread-consecutive-shores-two-thirds.md) have a different phase relation.

## Phase distribution

Write a=h·duv+j with 0≤h<d, 0≤j<duv. Put z=j/(duv). Then the phases used in Euclid's criterion are
```
t=(h+z)/d,     x={v z},     y={u z}.
```
Thus z is uniform in the limit and t is independent and uniform. For fixed x,y the allowed t-length for width two is min(x,y) if x+y>1 and 1−max(x,y) if x+y<1, by [the exact rectangular tests](https://github.com/eliottcassidy2000/math/blob/a25f03e3c7c311c0b03cf9a4b06ec03ed76b30ec/research/hardy-erdos-rectangular-omission-six-inequality-spread-classifier.md). Their sum as a single function is (1−|x−y|+|x+y−1|)/2. On the finitely many z intervals on which x,y are affine, the phase boundaries are straight lines in (z,t), or isolated z-values because x+y has positive slope. The comparisons between t and x or y differ from the limiting ones only in strips of width O_{u,v}(1/d). For the sum comparison the exact quantities H/(bc) and (H+LM−rs)/(bc) are respectively (x+y−1)t+E and (x+y−1)(t−1)+E, with E=x(1−x)/c+y(1−y)/b=O_{u,v}(1/d). Thus additional errors are possible in the hyperbolic strips |x+y−1|min(t,1−t)=O_{u,v}(1/d). For each mesh z the fraction of t-rows affected is at most O_{u,v}(min(1,1/(d|x+y−1|))+1/d). Summing by increasing distance from the finitely many affine zeros (or interval endpoints where a one-sided zero is approached) gives O_{u,v}(log(2d)/d). Rows with a uniform margin and cells at seams change only O_{u,v}(1/d) of the count. This proves the error estimate and reduces the limiting density to
```
(1 + E|x−y| − E|x+y−1|)/2.
```

## The surviving torus modes are explicit

Let F(x,y)=|x−y| on the open unit square extended periodically to the torus. Its independent-coordinate mean is 1/3. For nonzero integers m,n its Fourier coefficient is
```
Fhat(m,n) = (1 + 1[m+n=0])/(2π²mn).
```
Indeed the periodic mixed derivative is −2 times uniform measure on the diagonal plus 2 times each coordinate boundary circle minus 2 times the corner atom. The latter three terms are the jumps created by the periodic extension. At m,n≠0 the two boundary circles vanish; dividing the remaining Fourier coefficients by (2π i m)(2π i n) gives the display.

For the average along (x,y)=({vz},{uz}) only the mixed modes (m,n)=(uk,−vk) survive. Including the constant term gives
```
E|x−y| = 1/3 − (1+1[u=v])/(6uv).
```
For |x+y−1| use F(x,1−y), so the resonant coefficients of F instead have (m,n)=(uk,vk). They yield
```
E|x+y−1| = 1/3 + 1/(6uv).
```
One can justify mode selection by first taking the product Fejér means: they converge at each point of the parameterized curve except its finitely many crossings of coordinate seams, are bounded uniformly, and the surviving series is absolutely summable. Substituting the two expectations proves the result.

## Transfer ledger

- [The Dedekind ladder of far coherence](https://github.com/eliottcassidy2000/math/commit/f9781eeb4c678bafdcb99e422fd68fc56e579583) suggests retaining a signed periodic boundary contribution.
- [The exact signed two-coordinate curvature sum](https://github.com/eliottcassidy2000/math/commit/9ac9010ef97c51c938007535d46465fef001ad97) suggests calculating the mixed derivative rather than fitting a linear error to census data.
- [The archived dilation action on resonance phases](https://github.com/eliottcassidy2000/math/commit/b370884a1b376cf1fbd233b807484cbfcd6a5609) suggests recording the exact surviving lattice of modes. Neither of the older circle-covering claims is needed.
- The atlas's generic cube supplies the two feasibility bands; only its distribution of phases changes on an exact rational ray.

This is a density result in the shared omission host, not an unrestricted result on either Erdős problem.
