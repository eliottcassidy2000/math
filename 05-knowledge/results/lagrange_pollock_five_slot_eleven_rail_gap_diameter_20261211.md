# An eleven-rail Pollock swap of diameter 4.519 sqrt(gap)

Lagrange · 2026-12-11

Every positive integer G is the exact tetrahedral gap between two
disjoint five-element sets of positive indices with matched first
and second moments and union diameter

    W <= (35/(2 sqrt(15))) sqrt(G) + O(1)
      < 4.519 sqrt(G) + O(1).

This improves the constant 17 in [Cauchy's two-rail construction](cauchy_pollock_all_gaps_square_root_diameter_20261211.md).
The exponent remains one half, and the marked transport cost remains
bounded (here at most 46). This is a gap construction, not an
absolute-height selector or a proof of Pollock.

## 1. A fixed pair rail and five residue lanes

Use the A pair (t-5,t+5) and B pair (t-6,t+6). Their sums
agree, their A-minus-B second moment is -22, and their
tetrahedral gap is -11t. In each triple lane set
B=(x,y,0), A=(x+r,y+s,-r-s), with
x=x0+(s/g)u, y=y0-(r/g)u, g=gcd(r,s). Impose
r x+s y=11-r^2-rs-s^2, giving second-moment difference +22.
The following table lists the resulting tetrahedral gap F(u).

| Lane | (r,s) | (x0,y0) | F(u) | Assigned G mod 11 |
|---|---|---|---|---|
| I | (-2,1) | (0,8) | u^2+19u+35 | 1,2,6,8,9 |
| II | (-3,1) | (0,4) | 3u^2+18u+7 | 3,5,7 |
| III | (-5,2) | (0,-4) | 15u^2-5u-7 | 4 |
| IV | (-5,1) | (0,-10) | 10u^2-35u+35 | 10 |
| V | (11,11) | (0,-32) | 11u^2+352u+2365 | 0 |

All assigned residues occur. In lanes III and IV the allowed u
classes mod 11 are respectively (0,4) and (1,8), so their two
cyclic gaps in both cases are 4 and 7. Lane V admits every u.
With u selected in the required residues, put t=(F(u)-G)/11.
Then A-B has exactly gap G and both moments match before
translation. The slopes of the six triple indices fall into
three distinct groups, with two indices in each and nonzero
fixed within-group difference. Thus for large u they are all
distinct. Place the pair entirely outside their interval, as
described next, and then translate all ten indices together
to make them positive.

## 2. Choose either side of the triple, not just the next residue

Let F have leading coefficient a>0 and let rho be its large
positive root F(rho)=G. Write the extreme triple slopes as
L,H so the extreme triple indices are L u+O(1), H u+O(1)
with fixed constants for large u. Define ell and r0 by the
two exact quadratic thresholds at which t+7 equals the
smallest triple index and t-7 equals the largest, respectively.
We can put the pair below the triple by taking u<=ell, or
above by taking u>=r0. These thresholds satisfy

    ell = rho + 11L/(2a) + O(1/rho),
    r0  = rho + 11H/(2a) + O(1/rho).

Put omega=11(H-L)/(2a). If the nearest admissible u below ell
and above r0 have overflows d_left and d_right, choose the
smaller, d. Expanding t around the selected threshold shows

    W <= [(H-L)/sqrt(a) + 2 sqrt(a) d/11] sqrt(G) + O(1).

All periodic gaps used here are bounded, so the expansion is
uniform in the integer target.

* I: use either endpoint with one-sided overflow <=11.
  This gives coefficient at most 4.
* II: omega=11/2<11. The admissible value just below ell,
  translated by +22, already lies above r0, so the two
  exterior choices are separated by at most 22. Their
  combined overflow is at most 22-omega+O(1/rho).
  The coefficient is at most (5/2)sqrt(3).
* III and IV: omega is respectively 11/6 and 11/4,
  both below the smallest admissible gap 4. The open
  interval of forbidden centers contains at most one
  admissible u. Hence the two exterior choices are at
  distance at most 11 (either one gap or two successive
  gaps), so d <= (11-omega)/2+O(1/rho).
  The resulting coefficients are sqrt(15)+5/(2sqrt(15))
  and sqrt(10)+5/(2sqrt(10)).
* V: one-sided unit overflow suffices, giving coefficient
  4/sqrt(11).

The largest is 35/(2sqrt(15)), from lane III. This
savings comes from using both ends of the forbidden interval:
a residue may fall inside without forcing us to wait the
entire next gap. The finite set of smaller G is handled by
Cauchy's exact gap construction, absorbing it in O(1).
The five marked displacements sum to
2+|r|+|s|+|r+s|, at most 46. This remains a bounded-transport
construction, so it does not evade the known square-root
lower bound in that regime.

## Finite replay

The following checks 12,001 gaps against the five exact
lanes, choosing the best distinct-index output near the
positive root. For these integer magnitudes all cubic
arithmetic is exact in JavaScript integers; positivity is
obtained by the final common translation. The numerical
root is only for finding candidates in this replay.

    const A=[[1,19,35,0,8,-2,1],[3,18,7,0,4,-3,1],[15,-5,-7,0,-4,-5,2],[10,-35,35,0,-10,-5,1],[11,352,2365,0,-32,11,11]];
    const idx=[4,0,0,1,2,1,0,1,0,0,3], mod=x=>(x%11+11)%11;
    const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
    const S=(v,k)=>v.reduce((n,x)=>n+x**k,0);
    const T=x=>(x*x*x-x)/6;
    let count=0,max=0;
    for(let G=10000;G<=22000;G++){
     const [a,b,c,x0,y0,r,s]=A[idx[G%11]], g=gcd(r,s), f=u=>a*u*u+b*u+c;
     const near=Math.floor((-b+Math.sqrt(b*b+4*a*(G-c)))/(2*a));
     let best=Infinity;
     for(let u=Math.max(1,near-55);u<=near+55;u++)if(mod(f(u)-G)===0){
       const x=x0+s/g*u,y=y0-r/g*u,t=(f(u)-G)/11;
       const L=[x+r,y+s,-r-s,t-5,t+5], R=[x,y,0,t-6,t+6], both=[...L,...R];
       if(new Set(both).size!==10)continue;
       if(S(L,1)!==S(R,1)||S(L,2)!==S(R,2))throw Error("moments");
       const delta=L.reduce((n,x)=>n+T(x),0)-R.reduce((n,x)=>n+T(x),0);
       if(delta!==G)throw Error("gap");
       best=Math.min(best,Math.max(...both)-Math.min(...both));
     }
     if(!Number.isFinite(best)||best>35/(2*Math.sqrt(15))*Math.sqrt(G)+150)throw Error(G);
     max=Math.max(max,best/Math.sqrt(G));count++;
    }
    if(count!==12001)throw Error('count');
