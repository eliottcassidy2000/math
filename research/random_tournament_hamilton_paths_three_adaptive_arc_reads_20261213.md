# Three adaptive arc reads beat every fixed three-arc bank for random Hamilton paths

Let \(H\) be the directed Hamilton-path count in a uniform labeled tournament, \(R=H/(n!/2^{n-1})\), and \(a=2/[n(n-1)]\). For \(n\ge4\) the best exact expected explained variance from three adaptive arc reads is \(5a^2\), versus \(3a^2\) for the best fixed three arcs. This is a finite statement and concerns the optimal posterior mean as predictor, not exact reconstruction.

Use the independent fair arc signs. By the [Hamilton-path Walsh expansion](https://github.com/eliottcassidy2000/math/blob/e027a2e812c4389131a2621418b3c72f584fd23a/research/random_tournament_hamilton_paths_triangle_fourier_expansion_20261213.md), the constant term of \(R\) is 1; it has no odd-degree terms; its degree-two term is \(-a\) times the sum, over wedges, of the product of the two outward signs at the center. Terms of degree at least four disappear after at most three queries. This last fact remains true for adaptive querying, because any realized transcript of a deterministic decision tree is a cylinder described by precisely its queried signs. Extra independent randomization is just a mixture of such trees.

Let \(M_j\) be the posterior mean of \(R\) after \(j\) reads. Its martingale differences are orthogonal in \(L^2\). The first adds zero. The second adds a value of magnitude at most \(a\): there is at most one wedge on the two read edges. The third adds a fresh fair sign times a coefficient with magnitude at most \(2a\): it can create at most two new wedges, one with each old edge. Hence \(\operatorname{Var}M_3\le a^2+4a^2\).

To attain the bound, first read \(vu\) and \(vw\), writing signs outward from their common vertex \(v\). If those signs agree, read a fresh spoke \(vz\), where \(z\notin\{v,u,w\}\). Its two new wedge coefficients agree. If those signs differ, read the closing edge \(uw\). Writing the sign of that new edge outward from \(u\), the coefficients from the two leaf-centered wedges are opposite multiples of the old two signs; because the old signs differ, these coefficients again agree. Thus the third increment always has magnitude \(2a\), and the second always has magnitude \(a\).

For fixed reads, Walsh orthogonality instead gives \(a^2\) times the number of wedges made out of read edges; three pairwise incident edges (a star or triangle) give the maximum \(3a^2\), as in [Nemenyi's fixed-bank result](https://github.com/eliottcassidy2000/math/blob/a3db24563f0c399c1abd3318e41ed0a4be16c6b3/research/random_tournament_hamilton_path_optimal_fixed_arc_reads_20261213.md). At \(n=3\) the adaptive fresh-spoke branch is unavailable and reading all three edges gives \(3a^2\). For the unnormalized count \(H\), multiply both explained variances by \((\mathbf E H)^2\).


## Four reads: exact values at every order

With four adaptive queries, the maximum explained variance is \(10a^2\) for every \(n\ge5\), and \(9a^2\) at \(n=4\). Fixed reads give \(6a^2\) for \(n\ge5\), attained by a four-spoke star: at most six pairs can be wedges, and the only four-edge Fourier term instead requires a four-edge simple path, which contains only three wedges.

For adaptive queries, divide posterior fluctuations by \(a\). On a transcript the answer is the integer signed wedge sum plus \(\lambda\) times the signed four-edge path indicator, where \(\lambda=1/((n-2)(n-3))\) and the latter term is zero unless the four read edges form that path. For any fixed decision tree the explained variance in these units is a convex quadratic in \(\lambda\). For \(n\ge5\), \(0\le\lambda\le1/6\). A transcript of four calls can name at most eight vertices, so for an upper bound it suffices to check all query choices up to fresh-name symmetry on eight vertices at the endpoints \(0,1/6\). Once a new name is introduced, it retains its identity within that branch; all still-unnamed vertices are exchangeable. For a lower bound the same replay on five vertices at zero finds a tree with value 10 whose leaves all avoid the four-edge path. Its score is therefore 10 at every \(\lambda\), and it uses only five vertices. The same check on four vertices gives 9 (no fourth-degree contribution is possible).

The code below iterates exactly over the choices and uses integer terminal payoffs scaled by 36; applying the equally likely fair sign branches divides only by powers of two.

```js
const F4 = (n,q)=>{function F(E,k){if(E.length===4){let p=0,d=Array(n).fill(0),adj=Array.from({length:n},()=>[]);const out=(e,v)=>e[0]===v?e[2]:-e[2];for(let i=0;i<4;i++){let [x,y]=E[i];d[x]++;d[y]++;adj[x].push([y,E[i]]);adj[y].push([x,E[i]]);for(let j=0;j<i;j++)for(let t of E[i].slice(0,2))if(E[j][0]===t||E[j][1]===t)p-=out(E[i],t)*out(E[j],t);}
let b=0;if(k===5&&d.filter(z=>z===1).length===2&&Math.max(...d)===2&&n>=5){let v=d.indexOf(1),prev=-1,prod=1,l=0;for(;;){let x=adj[v].find(y=>y[0]!==prev);if(!x)break;prod*=out(x[1],v);[prev,v]=[v,x[0]];l++;}if(l===4)b=prod;}return {score:(6*p+q*b)**2,p,b};}let best={score:-1};for(let i=0;i<Math.min(n,k+1);i++)for(let j=i+1;j<Math.min(n,k+(i===k?2:1));j++){if(E.some(e=>e[0]===i&&e[1]===j))continue;let P=F([...E,[i,j,1]],Math.max(k,j+1)),Q=F([...E,[i,j,-1]],Math.max(k,j+1));let v=(P.score+Q.score)/2;if(v>best.score)best={score:v,edge:[i,j],P,Q};}return best;}return F([],0);};
for (const q of [0,1]) if(F4(8,q).score!==360) throw Error("upper");
if(F4(4,0).score!==324) throw Error("order four");
const t=F4(5,0);
function noPath(t){return t.edge ? noPath(t.P)&&noPath(t.Q): t.b===0;}
if(t.score!==360||!noPath(t))throw Error("lower");

```
