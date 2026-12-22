# All projected lines and planes in generic rational Kummer second quotients

2026-12-22. The [full support code](https://github.com/eliottcassidy2000/math/blob/a37b9f7d0d506e2b748ad16360b53540e7168490/research/shannon-kummer-generic-rational-second-chains-full-support-rank-law.md) gives a canonical high-rank subfamily. This note instead counts EVERY projected line and plane over the independent complex branch field, using [Hadamard's actual remaining-kernel filter](https://github.com/eliottcassidy2000/math/blob/0bdbfcd5b7cf13650acf1dc41b46c383cc1d43bd/research/hadamard-kummer-even-hyperedge-generic-galois-shear-rational-second-kernels.md). These are distinct from [Gauss's specialized star fully rational second torsion census](https://github.com/eliottcassidy2000/math/blob/aeb09bb94e817957b091c74bb851a97df06ed228/research/gauss-star-arithmetic-twelve-first-lagrangians-integral-socle-two-stage-count.md).

Let k>=4, g=1+(k-3)2^(k-2), s= C(k,2)-1, R=E_(k-2)=S^perp, S=E_2, r=dim R=2g-s. Write B_0 for the ordinary form and B_ij for the pair-collision shear. On R every B_ij is alternating: B_ij(v,v)=sum_(T contains ij)<v_T,delta_ij> = <v,eta_ij>. This vanishes by the actual kernel condition. Thus **every nonzero vector in R, not only in the high-rank canonical code, gives an admissible Galois-stable projected line.**

Let t=1+C(k,2), and for an edge mask lambda with one extra ordinary bit let A_lambda be the restriction to R of lambda_0 B_0 + sum lambda_ij B_ij. Let n(w) be the number of w-dimensional projected spaces satisfying all shear and ordinary isotropy tests and the actual residual kernel condition. Then

    n(0)=1, n(1)=2^r-1,
    n(2)=[2^(-t) sum_lambda 2^(2r-rank A_lambda) - 1 - 3(2^r-1)]/6.
    Q(w)=n(w) Lag(g-w) 2^(w(w+1)/2), w=0,1,2.

Here Q counts all marked rational admissible first-two quotient chains of that projected rank, not all ranks or all third-stage rational chains.

Proof: on an alternating space every ordered pair v,w satisfies the diagonal tests automatically. The character sum for the simultaneous cross-bilinear checks is the sum over all lambda of (-1)^(v^T A_lambda w), divided by 2^t. Summing first over w yields exactly 2^(2r-rank A_lambda). The dependent pairs are (0,0) and the three ordered pairs for each nonzero line. Each plane contains six ordered bases. For a qualifying W, first choose L containing W (Lag(g-w) choices), then all symmetric-graph lifts (2^binom(w+1,2)), exactly as in the previous note. The argument requires no independence heuristic.

## Exact new census

|k|g|r|n(1)|n(2)|
|---:|---:|---:|---:|---:|
|4|5|5|31|7|
|5|17|25|33554431|109134588587|
|6|49|84|19342813113834066795298815|952370437130429141479513215363549296430066347|

At k=5, the projected-line family alone has Q(1)/Lag(17)=511.996078521..., Q(2)/Lag(17)=101.637179720..., so the rank<=2 total gives **614.633258241... times Lag(17)**. This corrects the scope of our earlier 1.0078 times Lag(17), which counted only projections in the selected E_2 code, rather than all small projections. At k=6 the ratios are about 6.87195e10 and 4.80824e16 respectively.

Rank histograms (rank: number of masks):
k=4: {"0":2,"2":38,"4":88}
k=5: {"0":1,"6":10,"10":16,"12":40,"14":65,"16":227,"18":385,"20":620,"22":552,"24":132}
k=6: {"0":1,"14":15,"26":45,"28":60,"34":21,"36":15,"40":435,"44":140,"46":360,"48":162,"50":840,"52":1050,"54":1128,"56":1680,"58":2475,"60":3795,"62":1652,"64":6455,"66":7107,"68":7620,"70":6516,"72":10320,"74":7020,"76":3012,"78":2700,"80":912}

## Uniform asymptotic and exact individual-edge rank

For any nonzero lambda using an edge az, choose two further labels b,c. In each block with support T containing a,b,c, evaluate the full form on delta_ab,delta_ac. The value is

    lambda_0 + lambda_bc + sum_(z' in T minus {a,b,c}) lambda_az'.

Toggling z gives opposite values. Hence at least 2^(k-4) character blocks have nonzero form, implying that much rank on the full direct sum V before restriction. If only lambda_0 is nonzero, the full ordinary form has rank 2g. Restricting both arguments to R loses at most 2s in rank. Consequently for large k every nonzero lambda has rank at least 2^(k-4)-2s. This proves that the zero test pencil has no nonzero coefficient relation at sufficiently large k and gives

    n(2)=2^(2r-t)/6 * (1+O(2^(t-2^(k-4)+2s)+2^(t-r))).

In particular simultaneous pair tests have the same leading density as t independent bits even though the forms themselves share support, and the error is bounded directly by the actual character-block geometry.

There is a sharper exact rank for a single collision. Map R to the N=2^(k-2)-1 named block coordinates <v_T,delta_ij>. The annihilator of its image is the intersection of the separate ij-block pair span with S. A vector in this intersection is a combination of eta_pq. On every triple not containing both i,j, all three edge coefficients must agree (the only relation on the three pair classes). These triples force all edge coefficients except ij equal: the triangles through the other labels link the i and j stars along the complementary edges. Subtract the all-edge relation, leaving just eta_ij. Therefore the image is exactly the even-weight hyperplane of F2^N, whose dot pairing is nondegenerate because N is odd. The rank of B_ij|R is exactly N-1=2^(k-2)-2. This matches the observed lowest positive ranks 2,6,14; we do not claim it is universally the minimum of the entire pencil.

## Three fresh archive mechanisms

- [Eight-spoke exterior volume bit](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/nemenyi_pfaffian_eight_spoke_volume_three_pencil_invariants_20261212.md): all three two-plane bases, rather than one arbitrarily marked vector pair, carry the same contracted read. Here six ordered bases are the exact quotient factor.
- [October S72 sign-even tournament Walsh cone](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/session72_even_graph_unifying_carriers_20261026/session72-root/check_walsh_cone.py): invert the actual marked mask bank before grouping orbits. Here the Fourier bank has precisely one edge bit per pair and one additional ordinary-form bit.
- [Perfect Walsh scores at the rank boundary](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/research/reconnection-perfect-walsh-extremes-binary-rank-boundary.md): perfect simultaneous readouts count via exact binary rank, not independent marginal probabilities. Here the rank-sum identity yields the density and explicit error without a probability model.

## Exact replay (Node.js or any modern JS)

```js

function dot(x,y){let z=x&y,p=0;while(z){z&=z-1n;p^=1}return p}
function rank(a,n){a=a.slice();let r=0;for(let i=0;i<n&&r<a.length;i++){let b=1n<<BigInt(i),j=r;while(j<a.length&&!(a[j]&b))j++;if(j===a.length)continue;[a[r],a[j]]=[a[j],a[r]];for(j=r+1;j<a.length;j++)if(a[j]&b)a[j]^=a[r];r++}return r}
function nullbasis(a,n){a=a.slice();let r=0,piv=[];for(let i=0;i<n&&r<a.length;i++){let b=1n<<BigInt(i),j=r;while(j<a.length&&!(a[j]&b))j++;if(j===a.length)continue;[a[r],a[j]]=[a[j],a[r]];for(j=0;j<a.length;j++)if(j!==r&&(a[j]&b))a[j]^=a[r];piv.push(i);r++}let out=[];for(let i=0;i<n;i++)if(!piv.includes(i)){let x=1n<<BigInt(i);for(let j=0;j<r;j++)if(a[j]&x)x|=1n<<BigInt(piv[j]);out.push(x)}return out}
function calc(k){
 let pairs=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)pairs.push([i,j]);
 let rows=[],subs=pairs.map(()=>[]),nf=0;
 for(let s=0;s<1<<k;s++){let T=[];for(let i=0;i<k;i++)if(s>>i&1)T.push(i);if(T.length<3)continue;if(T.length%2)T.push(k);
 let d=T.length-2,last=T.at(-1),basis=T.slice(0,d).map(i=>(1<<i)^(1<<last));
 for(let i=0;i<d;i++){let r=0n;for(let j=0;j<d;j++)if(i!==j)r|=1n<<BigInt(nf+j);rows.push(r)}
 pairs.forEach(([i,j],p)=>{if(!T.includes(i)||!T.includes(j))return;let b=0n;basis.forEach((x,h)=>{if(((x>>i)^(x>>j))&1)b|=1n<<BigInt(nf+h)});subs[p].push(b)});nf+=d;
 }
 let R=nullbasis(subs.map(a=>a.reduce((x,y)=>x^y,0n)),nf),n=R.length;
 function project(b){let out=0n;R.forEach((x,i)=>{if(dot(x,b))out|=1n<<BigInt(i)});return out}
 let B=subs.map(a=>{let m=Array(n).fill(0n);for(let b of a){let p=project(b);for(let i=0;i<n;i++)if(p>>BigInt(i)&1n)m[i]^=p}return m});
 B.unshift(R.map(x=>{let y=0n;for(let i=0;i<nf;i++)if(x>>BigInt(i)&1n)y^=rows[i];return project(y)}));
 for(let b of B)for(let i=0;i<n;i++)if(b[i]>>BigInt(i)&1n)throw Error('not alternating');
 let distr={},M=Array(n).fill(0n),prev=0;
 for(let z=0;z<1<<B.length;z++){let gray=z^(z>>1);if(z){let i=31-Math.clz32(gray^prev);for(let j=0;j<n;j++)M[j]^=B[i][j]}prev=gray;let r=rank(M,n);distr[r]=(distr[r]||0)+1}
 let sum=Object.entries(distr).reduce((v,[r,c])=>v+BigInt(c)*(1n<<BigInt(2*n-Number(r))),0n)/BigInt(1<<B.length);
 let lines=(1n<<BigInt(n))-1n, planes=(sum-1n-3n*lines)/6n;
 return {k,nf,n,distr,sum:String(sum),lines:String(lines),planes:String(planes)};
}

console.log([calc(4),calc(5),calc(6)]);
```

All matrices constructed in actual even-subset quotient bases, with diagonals tested after restriction. The census uses all 128+2048+65536 masks. Generic full-B[2] rationality remains impossible; rational individual second quotients are plentiful, and higher-rung arithmetic descent is still open.
