# The central two-coset Hamilton-path seam and its exact matching cost

2026-12-10 · cauchy

The [three-step prescribed-endpoint theorem](cauchy_lovasz_three_ap_steps_prescribed_hamilton_path_20261210.md) uses two ordinary matching layers and hence needs at least three difference cosets. At two cosets the central return \(a=-1\bmod m\) is a genuine obstruction if the exceptional layer is left untouched. Allowing dominoes on that layer closes **every endpoint at this return**, with an exact minimum count of exceptional dominoes. This is a narrow two-coset result in the [Lovász program](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not the full two-coset classification.

## Central return: precise cost of exceptional dominoes

Use two cosets of \(\langle w\rangle\), with \(m=|\langle w\rangle|\ge3\), steps \(u,u+w,u+2w\). Force winding one on the ordinary coset and low flux on the exceptional coset. Given compatible endpoints let \(\ell\) be the exceptional interval length \(0\le\ell<m\). As in the earlier return formula, the baseline return is \(\pi=\sigma_B R_a\), \(B=[0,\ell]\). Assume \(a=-1\) (in these coordinates \(a=t+1\)). Then \(\pi\) fixes \(1,\ldots,\ell\) individually and cycles the outside vertices \(0,m-1,\ldots,\ell+1\). Thus the number of baseline circuits is \(\ell+1\). Moving the exceptional matching through \(R_a\) places its adjacent pairs inside \([1,\ell]\), while the ordinary matching can use any circle edge.

On the quotient by baseline circuits the physical path \(0,1,\ldots,\ell,\ell+1\) is a cycle whose two outside endpoints are the same quotient vertex. If \(\ell=m-1\), use the circle whose outside endpoint is the single vertex 0. (For \(\ell=0\) there is only one circuit.) Links outside this cycle are loops and do not connect separate circuits. Any Hamilton completion must select links whose union connects the quotient, since transpositions cannot connect distinct sets of baseline circuits unless some selected pair crosses between them. It therefore needs at least \(\ell\) dominoes in total.

The minimum number of **exceptional** dominoes, with no restriction on how many ordinary dominoes are used, is
\[
 e_{\min}=
 \begin{cases}
 \max(0,\lceil\ell/2\rceil-1),&0\le\ell<m-1,\\
 \lfloor\ell/2\rfloor,&\ell=m-1.
 \end{cases}
\]
For \(\ell<m-1\), at most \(\lfloor(\ell+2)/2\rfloor\) links connecting distinct baseline circuits can be in the ordinary matching, since only the \(\ell+2\) physical sites of that path are incident to such links. For \(\ell=m-1\) an ordinary matching has at most \(\lfloor m/2\rfloor\) links. These give the lower bounds.

For odd \(\ell\), or for \(\ell=m-1\), use the path \(0-1-\cdots-\ell\), making edges of even start ordinary and those of odd start exceptional. These attain both bounds. For even \(0<\ell<m-1\), take the full path from \(0\) to \(\ell+1\), again coloring by even and odd starts, but drop any one internal odd-start edge. The even-start ordinary edges include both outside edges; the remaining quotient is a tree with \(\ell\) edges. It attains the claimed lower bound with one fewer exceptional edge than the one-sided path. Every selected quotient tree merges the initial circuits into one, regardless of the order of the matching layers. At \(\ell=0\) use the baseline without changes. Thus every compatible endpoint in this central-return case is attained, with total domino minimum exactly \(\ell\).

## Three elementary one-coset obstructions

In a cyclic difference group with one coset, write the steps as \(a,a+1,a+2\bmod m\), and prescribe start 0. Here endpoints are not universally attainable.

* With \(a=0\), the endpoints are exactly the odd residues and the residue \(m-1\). Delete self-loops for paths. If the exceptional type is low, every outside zero would be a loop, so only the length \(m-1\) can work, using step 1 throughout. For high type with endpoint \(e=\ell<m-1\), the outside tiled interval has no dominoes (every domino has a zero), so the path uses step 2 at \(m-1,0,\ldots,e-1\), and step 1 at the other nonterminal vertices. If \(e\) is odd, it visits the even strand, wraps at \(m-1\) to 1 and finishes on the odd strand at \(e\). If \(e>0\) is even, it lands at \(e\) too early. End \(e=0\) is not a path endpoint for a spanning path of positive length.
* With \(a=-2\), reflect the preceding list (equivalently use endpoints whose negatives are odd or \(m-1\)).
* With \(a=-1\), the nonloop graph is the ordinary cycle with both directions, and the only endpoints from 0 are its two neighbors.

These are exact obstructions, not a claim about arbitrary \(a\) at index one. The other two-coset returns are also not classified here.

## Replay and old sources

The replay checks the optimum by enumerating both matchings through \(m=12\), and independently enumerates the three degenerate one-coset path families through \(m=15\).

~~~js

function pathM(start,len){
 const out=[];function go(i,A){if(i>=start+len-1){out.push(A);return;}go(i+1,A);go(i+2,A.concat([[i,i+1]]));}
 go(start,[]);return out;
}
function cycM(n){return pathM(0,n).concat(pathM(1,n-2).map(A=>A.concat([[n-1,0]])));}
function mul(p,E){for(const [i,j] of E)[p[i],p[j]]=[p[j],p[i]];return p;}
function one(p){let i=0,n=0;do{i=p[i];n++;}while(i!==0);return n===p.length;}
let central=0,basic=0;
for(let m=3;m<=12;m++)for(let l=0;l<m;l++){
 const B=cycM(m),old=Array.from({length:m},(_,i)=>{
  const x=(i+m-1)%m;return x<l?x+1:x===l?0:x;
 });
 let best=Infinity, bestTotal=Infinity;
 for(const A of pathM(1,l))for(const E of B){
  const R=mul(mul(Array.from({length:m},(_,i)=>i),A),E);
  if(one(R.map(i=>old[i]))){best=Math.min(best,A.length);bestTotal=Math.min(bestTotal,A.length+E.length);}
 }
 const expect=l===m-1?Math.floor(l/2):Math.max(0,Math.ceil(l/2)-1);
 if(best!==expect||bestTotal!==l)throw Error([m,l,best,expect,bestTotal]);
 central++;
}
for(let m=3;m<=15;m++)for(const a of [0,-1,-2]){
 const ends=new Set();
 function go(x,S,k){if(k===m){ends.add(x);return;}for(let j=0;j<3;j++){
  const y=(x+a+j+m)%m;if(!(S&(1<<y)))go(y,S|(1<<y),k+1);
 }}
 go(0,1,1);
 for(let e=1;e<m;e++){
  const p=x=>x%2===1||x===m-1;
  const z=a===0?p(e):a===-2?p(m-e):e===1||e===m-1;
  if(ends.has(e)!==z)throw Error([m,a,e,ends]);basic++;
 }
}
console.log({central,basic});
~~~

- The [order-nine tournament syndrome join](https://github.com/eliottcassidy2000/math/commit/030db5a2851927a18ac3ad387bd56fbf0d5e1790) suggested distinguishing all fixed outside coordinates from the confined layer where an exchange is actually legal.
- The [July braid-arrangement missing-region argument](https://github.com/eliottcassidy2000/math/commit/c397be932819171ef4af5516be9d2abcef76630a) suggested counting a genuine circuit quotient before asking how many exchanges are required. Here the outside endpoints are one quotient vertex, even when they are distinct physical sites.
- The [near-edge Pell packing note](https://github.com/eliottcassidy2000/math/commit/6bd7d9fc8b25a3905545dcae9b5841b731f40227) suggested retaining the exact edge loss instead of only the coarse growth rate. In this instance the two-sided tree saves one exceptional domino at even interval lengths.
- The seminar's weighted incidence and gain examples are a reminder that matching support alone need not certify escape with arbitrary marks. This result only optimizes the unmarked path construction.

Next: resolve the remaining two-coset returns, perhaps by proving when one cyclic matching alone can connect the actual cycles of \(\sigma_B R_a\).
