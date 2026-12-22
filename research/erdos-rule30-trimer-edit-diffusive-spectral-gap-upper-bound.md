# Rule 30 trimer edit graph: exact structure factor and diffusive obstruction

22 December 2026. Extends [Shannon's complete long-slide edge law](https://github.com/eliottcassidy2000/math/blob/87f1abbd601e53ce28162fbf784c599c973c8237/research/shannon-rule30-trimer-edit-full-edge-degree-generating-law.md). This is the auxiliary Hamming-edit graph, NOT Rule 30's deterministic physical time.

**Theorem.** Fix 0<alpha<1/3, n->infinity, k/n->alpha. The combinatorial Laplacian gap of the mixed trimer charge component satisfies

    limsup n^2 lambda_2 <= 8 pi^2 (2-3 alpha)/(2-5 alpha)^3.

The physical single-bit proposal chain (choose one of n bits uniformly and reject an illegal edit) therefore has relaxation time at least asymptotically n^3/[8 pi^2 (2-3 alpha)/(2-5 alpha)^3]. This is a rigorous upper bound on the gap, not a matching lower bound. Long slides do not remove the diffusive bottleneck.

## Exact finite law

Write m=n-3k>0, s=k+m=n-2k. Each mixed word has a unique tiling with m physical monomers 0 and k trimers 111 or 110. Let Z be the monomer positions on the named ring. For an integer mode h not 0 mod n, q=2 pi h/n, take

    f(Z)=sum_(z in Z) exp(i q z).

Rotation invariance makes its mean zero. Recoloring a trimer does not change f. A length-l slide transports exactly one monomer by 3l, so the square increment is 4 sin^2(3 q l/2). Shannon's exact edge count divided by the vertex count is

    e_l = m 2^(-l) binom(s-l-1,k-l)/binom(s-1,k).

(This follows either from positional marking or the ratio of his edge and vertex formulas.) Thus the exact Dirichlet energy per vertex is E = sum_(l=1)^k 4 e_l sin^2(3 q l/2). Each undirected edge is counted once; this is the usual combinatorial Laplacian, not the normalized Laplacian.

Mark a uniformly chosen monomer. The ordered gaps of trimers form a uniform weak composition of k into m parts, because colorings contribute the same factor 2^k. Between the marked monomer and the j-th later monomer there are j+3A_j physical steps, where A_j is the sum of the first j gaps. For 1<=j<m,

    P(A_j=a) = binom(a+j-1,a) binom(k-a+m-j-1,k-a)/binom(s-1,k).

Therefore the exact static structure factor is

    V=E|f|^2 = m [1+sum_(j=1)^(m-1) sum_(a=0)^k P(A_j=a) cos(q(j+3a))].

Whenever V>0, lambda_2<=E/V. These identities handle every finite mode. Some modes vanish identically (e.g. q=2pi/3 when 3|n, since successive monomers occupy successive mod-3 classes, equally often). Do NOT divide by a vanished mode.

## Proving the asymptotic low-mode susceptibility

Use h=1. Set u=j/m. The distribution of A_j is beta-binomial: sample P~Beta(j,m-j), then A_j~Bin(k,P). Integrating the binomial probability against the beta density gives exactly the stars-and-bars formula above. Hence E A_j=ku and Var A_j=k(k+m)u(1-u)/(m+1).

Uniformly in j, E|A_j-ku|^3=O(n^(3/2)). For detail, the beta variable has centered fourth moment O(m^(-2)): with a=j,b=m-j, its fourth central moment is
3ab[2(a-b)^2+ab(m+2)]/[m^4(m+1)(m+2)(m+3)], bounded by C/m^2. Conditional binomial centered fourth moment is O(k^2+k) uniformly in P (expand the independent centered Bernoulli terms). The inequality (x+y)^4<=8(x^4+y^4) gives fourth moment O(n^2) for A_j-ku, and Hölder gives the claimed third moment.

Since q(j+3ku)=2pi u, the characteristic-function expansion is uniform:

    E exp(i q(j+3A_j))
      = exp(2pi i u) [1 - (9q^2/2) Var A_j + O(n^(-3/2))].

All constant terms cancel by the geometric sum over j=0,...,m-1. The Riemann sum of u(1-u) cos(2pi u) tends to its integral -1/(2pi^2), by two integrations by parts. Multiplying out gives

    V ~ 9 m k(k+m)/n^2.

In particular V is positive and order n in the specified density regime. This is the long-wave susceptibility of the physical monomer register, not an independence approximation.

For the energy, e_l/m=2^(-l)(k)_l/(s-1)_l tends to r^l, r=alpha/(2(1-2alpha)). The ratios in the falling factorial are bounded by 1 uniformly; geometric domination of l^2 2^(-l) permits passage to the limit. Since sin^2(3pi l/n) <= (3pi l/n)^2,

    E ~ (36 pi^2 m/n^2) sum_(l>=1) l^2 r^l
      = (36 pi^2 m/n^2) r(1+r)/(1-r)^3.

Taking E/V yields the stated constant after simplifying. The rejection chain is I-L/n; its second largest eigenvalue is 1-lambda_2/n. The conclusion also holds up to the corresponding factor 2 for the additional half-lazy version. No equality or physical cellular-automaton mixing conclusion follows.

## Finite replay

Literal words and all Hamming-one edits through n=18, all mixed positive charges and both modes 1,2: all 90 cases agree with the formulas to absolute error <4.5e-13 (float replay, proof above exact). For alpha=1/5, n=30,60,120,240,480 the scaled Rayleigh bounds are 93.1322,103.7559,107.8296,109.3805,110.0120, approaching 110.53957.

```javascript

function choose(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v*= (n+1-i)/i;return v;}
function formula(n,k,h=1){let m=n-3*k,s=n-2*k,q=2*Math.PI*h/n,den=choose(s-1,k),v=m;for(let j=1;j<m;j++){let z=0;for(let a=0;a<=k;a++)z+=choose(a+j-1,a)*choose(k-a+m-j-1,k-a)/den*Math.cos(q*(j+3*a));v+=m*z}let e=0;for(let l=1;l<=k;l++)e+=m*2**(-l)*choose(s-l-1,k-l)/den*4*Math.sin(3*q*l/2)**2;return [v,e];}
function sites(x,n){let z=[],k=0;for(let i=0;i<n;i++)if(!(x>>i&1)){let r=0;while(r<n-1&&(x>>((i-r-1+n)%n)&1))r++;if(r%3===1)return null;k+=Math.ceil(r/3);if(r%3===0)z.push(i);}return z.length&&n-3*k===z.length?[k,z]:null;}
function replay(){let cases=0,maxerr=0;for(let n=4;n<=18;n++){let S=new Map;for(let x=0;x<2**n;x++){let p=sites(x,n);if(p)S.set(x,p)}for(let h of [1,2]){let vals=new Map;for(let[x,[k,z]]of S){let re=0,im=0;for(let i of z){re+=Math.cos(2*Math.PI*h*i/n);im+=Math.sin(2*Math.PI*h*i/n)}vals.set(x,[k,re,im]);}
let stats={};for(let[x,[k,a,b]]of vals){if(k===0)continue;let u=stats[k]??=[0,0,0];u[0]++;u[1]+=a*a+b*b;for(let i=0;i<n;i++){let y=x^(1<<i),v=vals.get(y);if(x<y&&v&&v[0]===k)u[2]+=(a-v[1])**2+(b-v[2])**2;}}for(let[k,[N,V,E]]of Object.entries(stats)){let [v,e]=formula(n,+k,h);let err=Math.max(Math.abs(v-V/N),Math.abs(e-E/N));if(err>1e-8)throw Error(JSON.stringify([n,k,h,v,e,V/N,E/N]));maxerr=Math.max(maxerr,err);cases++;}}}return {cases,maxerr};}

console.log(replay());
```

## Three historical mechanisms

- [March tournament flip Markov spectrum, all tiling bits free](https://github.com/eliottcassidy2000/math/commit/ff1b389f6ff3ae8f73959ebc6c631bfbb01276ee): full cube Fourier gives its exact flip gap. The trimer constraint creates a much slower physical transport mode despite still changing only one bit.
- [June LRC odd-cycle apex least-eigenvalue certificate](https://github.com/eliottcassidy2000/math/commit/6d860f66aecf99b8310321b7773c4c5a8c6c470e): same phase sum squared is a literal autocorrelation register; here we bound the gap from above via the evolving marked monomers.
- [June THM-499 spectral boundary for tournament Hamilton paths](https://github.com/eliottcassidy2000/math/commit/28036b5a381a46d33ffa1e0b06d51a5b06d3dff2): cycle counts alone do not determine disjointness. In this edit graph, degrees and edge counts alone likewise cannot supply the transport susceptibility; the actual spatial mark is essential to this variational bound. This analogy does not assert degree-cospectral counterexamples in the trimer family.

Parmenides's two-sided information register suggests retaining both location and charge, even though only the monomer-location wave enters this test. Next: seek a comparison to a hard-rod exclusion chain with a matching lower bound; the stable Rule30 center-column problem remains separate.
