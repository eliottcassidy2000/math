# Exact spread-three frequency at a fixed rational aspect ratio

For exactly proportional shores b=pm,c=qm with distinct coprime positive p,q and m tending to infinity, the fraction of counts needing spread three is

    1/2 - 1/(6pq).

Thus aspect ratio 2:1 gives 5/12, 3:1 gives 4/9, and 3:2 gives 17/36. Squares give 1/4, and this limit is different from the [generic irrational phase law](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) as well as from fixed additive differences.

Apply the limiting phase bands of the linked note. The variables T=a/(bc) and Z=frac(a/(pqm)) converge jointly to independent uniform phases: write a=pqm h+j with 0<=h<m and 0<=j<pqm, so T=h/m+j/(pq m^2). Therefore X={qZ}, Y={pZ} are the two omission phases. The phase boundaries have zero measure since p,q>0 and the lines have finitely many breaks. The first width-two band has measure I=E[min(X,Y) 1[X+Y>1]], and the second has the same measure by full reflection. Reflecting (X,Y) within I gives the useful identity

    1-2I = 1/2 - (E|X+Y-1| - E|X-Y|)/2.

To compute the difference, partition Z=(J+S)/(pq), with S uniform in [0,1] and J uniform mod pq. By CRT, conditionally on S, X and Y have independent uniformly chosen cell indices with the same within-cell coordinate S; in 1-Y that coordinate is instead 1-S. For a common threshold t, the survival probabilities in each marginal are constants plus the indicators S>{pt} and S>{qt} divided by p and q (the assignment of p,q to X,Y is immaterial). Hence

    Pr(X>t,Y>t)-Pr(X>t,1-Y>t)
      = min({pt},1-{pt},{qt},1-{qt})/(pq).

The absolute-value difference is twice the integral of this indicator difference, by the survival formula for the minimum and equality of the marginal means.

Finally the integral of that minimum is 1/6. Use layer cake over s in [0,1/2]: it equals integral Pr({pt} and {qt} both in (s,1-s)) ds, with t uniform. The constant Fourier terms contribute integral (1-2s)^2 ds=1/6. Nonconstant surviving terms have indices qn,-pn, n nonzero, by coprimality. Their factors are proportional to sin(2 pi qn s) sin(2 pi pn s)/n^2, whose integrals over [0,1/2] vanish by sine orthogonality when p!=q. The paired series is absolutely summable, so this integration is legitimate. For p=q=1 use X=Y and the minimum integral 1/4 directly. All conclusions concern the shared omission host.
