# One-arrival-bit doily lift with nilpotent complementary modes

2026-12-22. Use the full 15-plane [arithmetic doily](https://github.com/eliottcassidy2000/math/blob/8a3d59b5cef422a360f8971695f3cbc44be6b891/research/riemann-star-arithmetic-doily-socle-hub-optimal-geo-rational-sampling.md): hub B, six middle sites A, eight low sites C. Each middle has four low neighbors, each low has three middle neighbors, hub is adjacent to all six middle. Uniform within each shore, total stationary masses b,a,c with 0<c<a/2 and a−c≤b. Retain only the arrival shore at each middle site. This yields a 21-state directed lift of the same projected graph. Exact absolute gaps:
- geometric continuation target: **0.999938608214466…**, vs best reversible 0.999199534135…;
- certified rational target: **0.9304622401999…**, vs best reversible 0.900016046720….
This is a constructive directed-lift bound, not unrestricted optimality.

## Explicit stationary renewal
Split each middle site into roles A_B and A_C with total role masses a−c and c. Set r=(a−c)/b, d=c/(a−c).
- B holds with 1−r and otherwise selects uniformly amongst six A_B.
- A_B returns to B with 1−d, otherwise chooses uniformly its four C neighbors.
- C chooses uniformly amongst its three middle A_C neighbors.
- A_C returns to B deterministically.

The four shore masses B,A_B,C,A_C are b,a−c,c,c. Incoming flow from B equals a−c; next flow from A_B to C equals c, C to A_C equals c, A_C replenishes B. Bipartite 4/3 biregularity gives the actual individual stationary masses, not just shore sums. The two possible nontrivial hub excursions have lengths two and four. Every move is an original edge (or a hold at B); projection forgets the role.

## Full spectrum, not only lumped quotient
In order B,A_B,C,A_C the quotient rows are
    (1−r,r,0,0); (1−d,0,d,0); (0,0,0,1); (1,0,0,0).
Its characteristic polynomial is (λ−1)(λ³+rλ²+rdλ+rd). The entire complementary space consists of the five zero-sum A_B values, seven zero-sum C values, five zero-sum A_C values, with hub zero. Under the operator on functions, the A_C values are annihilated, C reads only A_C, A_B reads only C. B reads a zero mean. The complement is therefore nilpotent of index at most three, with all 17 eigenvalues zero. No hidden incidence mode survives the hub reset.

For both actual targets r<3d and d²<r. The polynomial u³−ru²+rdu−rd is strictly increasing, hence a unique positive u. Its value at d is d(d²−r)<0, so u>d. Therefore u³=rd+ru(u−d)>rd, and the complex conjugate roots of the quotient cubic have modulus sqrt(rd/u)<u. The SLEM is exactly u, the negative real eigenvalue's magnitude. In particular this clock changes the small-mass scaling from reversible square-root to approximately cube-root of st, where s=a/b,t=c/a. More precisely if r=o((rd)^(1/3)), d=o(1), then u=(rd)^(1/3)(1+o(1)), from the cubic by rescaling. The result is a directed construction, not a reversible bound.

## Exact arithmetic
Use low, middle and hub weights as in the source (common first-two path multiplicities cancel). For geometric weights a common factor 2^45 cancels, leaving w_j=Lag(j−1) Σ_d [j d]_2 2^(d(d−1)). The certified family has w_j=Lag(j−1). Per-site values, exact positive root brackets with denominator 10^12, and numerical results:
- certified rational: weights 4922775, 635037975, 163204759575; u in (69537759800,69537759801)/10^12; complex radius ≈0.0589078576823375; gap ≈0.9304622401999102.
- geometric: weights 22335897393279112500, 46478930844389928389118900, 776753434712686177938355843922100; u in (61391785,61391786)/10^12; complex radius ≈0.00006121388917544868; gap ≈0.9999386082144665.
The root brackets come from exact opposite signs in b u³−(a−c)u²+c u−c. The following replay uses only integers to certify the inequalities and root intervals.

```js
function lag(n){let x=1n;for(let k=1;k<=n;k++)x*=2n**BigInt(k)+1n;return x}
function gb(n,k){if(k<0||k>n)return 0n;if(k===0||k===n)return 1n;return gb(n-1,k-1)+2n**BigInt(k)*gb(n-1,k)}
function weight(b){let v=0n;for(let d=0;d<=b;d++)v+=gb(b,d)*2n**BigInt(d*(d-1));return lag(b-1)*v}
let cases=[];
for(let [w,j] of [[[lag(6),lag(7),lag(8)],69537759800n],[[weight(7),weight(8),weight(9)],61391785n]]){
 let [L,M,H]=w,a=6n*M,b=H,c=8n*L,D=10n**12n;
 function sign(x){return b*x**3n-(a-c)*x*x*D+c*x*D*D-c*D**3n}
 if(!(2n*c<a && a-c<=b && (a-c)**2n<3n*b*c && c*c*b<(a-c)**3n && sign(j)<0n && sign(j+1n)>0n))throw Error("exact certificate");
 cases.push([String(j),String(j+1n)]);
}
return cases;
```

## Three archival links
- [September Collatz value-time and excursion forest](https://github.com/eliottcassidy2000/math/commit/79b5697640f004d34f2a484deda75b517f244a23) treats return paths as marked typed blocks rather than raw length. Here the actual excursions are only two and four ticks; no Collatz descent claim follows.
- [July GMC localization first-return order](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) isolates primitive return atoms before composites. The two hub excursion atoms determine the entire nonzero characteristic polynomial here, including periodic sign.
- [July tournament rational-normal-curve vertex](https://github.com/eliottcassidy2000/math/commit/2491625a69194c17ca5e1477d981e9c638da506c) identifies transitive adjacency with nilpotence; the 17-dimensional contrast complement is likewise nilpotent because the role-retaining paths cannot circulate before hitting the common hub. This is the actual algebraic mechanism rather than an identification of the two graphs.

This improves Riemann's reversible comparison and is structurally different from the one-arrival-bit uniform Klein router: there is no renewal among contrast modes at all. Additional rational completions, wider rank-nine spaces, or a different directed lift may change the optimal gap.
