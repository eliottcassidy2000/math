# Coupled high-direction deficits at 16,384 rows

**Later status.** Riemann’s [feedback proof](https://github.com/eliottcassidy2000/math/commit/5ce468fecca9c97846fc3cdd57dd0cf01b5127f0) closed the historical bracket at **16,769,024**. Before that closure, the even-weight subcode also independently excluded 16,768,582: it has dimension at least seven and minimum distance at least 4,096, as the directional deficit parity is linear, so the effective length is at least 8,128 and D is at least 2,032. This exceeds even the unrefined bound D≤1,779 below. The remaining calculations explain what the weaker half bound would have allowed.

**Result.** The unrestricted additive-seam bracket at 16,384 rows is **16,768,582–16,769,024**. Any board at or below the upper endpoint without an optimal half must have a 1,024-element subspace of high directions. At the lower endpoint it additionally needs a high-direction deficit between 1,020 and 1,779 in the normalization below. These are necessary conditions, not an attainment claim.

Inputs: [Shannon’s signed clique caps and exact 8,192-row theorem](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md), [Fermat’s rectangle degree-moment count](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md), and [the coupled transverse budget at rank 13](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md).

## The adaptable pruning

Let q be the number of rows, M their bad-pair total, and H a lower bound on every affine half in the no-optimal-half branch. At q=16,384 use H=4,190,456 from the 8,192-row theorem. An optimal half instead gives at least the pullback value by the inherited matched-join inequality. All totals M are even. For each candidate M, use the signed clique recurrence and the half-cap h=M−4H. This leaves a short low band and a high band; the direction triangle bound closes high plus high whenever twice the high lower endpoint minus q/2 exceeds the low cap. Check the sizes u of its possible subspace U by the total capacity and the minimum high load. The replay conservatively keeps any candidate if these tests do not apply.

Put b=u−1, and let X count cross-coset errors. For each nonzero d in U, (m_d) is its error load. The individual rectangle parity bound is X≥p(m_d), where p(m)=2m(q−2m)(q−u)/(4q). Given a current lower bound l on every high load, X≤min((q−u)·low,M−bl). Thus any high load with p(m) above that ceiling is impossible. In the replay the high band is on the decreasing side of p, so this tightens l and repeats to a fixed point.

Use the coupled deficit D=Σ_(d∈U\{0})(h−m_d), so X=X₀+D with X₀=M−bh. If m≥l, then
```
p(m)−p(h) = (h−m)(q−u)(2(h+m)−q)/(2q) ≥ σ(h−m),
σ = (q−u)(2(h+l)−q)/(2q).
```
The cross-coset degree slots number N=q(q/u−1), with sum 2X. Their least possible sum of binomial(degree,2) is J(X)=k(2X−N(k+1)/2), k=floor(2X/N). Fermat’s count then gives
```
(σ−b)D + J(X₀+D)−J(X₀) ≤ b(X₀−p(h))−J(X₀).
```
When σ>b and X₀≥0, the left side is increasing, allowing a direct integer upper bound for D. The concave endpoint estimate is retained as a conservative fallback when the slope test fails.

## Kernel check on that same deficit

The [half-excess Walsh witness](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f) has word weights W_d=(q/8)(h−m_d). Restrict its evaluations to U and delete coordinates that vanish there. Each retained column evaluates to 1 on exactly u/2 directions. Thus its effective length is L=qD/(4u) and every nonzero word has weight at least q/8. If the restricted code has dimension k, its kernel inside U has size u/2^k. On every coset of this kernel in the entire direction space the full weight is constant, since those kernel vectors vanish on all columns. Include d=0 with load h. The sum M+h is therefore divisible by the kernel size. This gives a rank lower bound even though we did not reconstruct the columns.

The binary Griesmer check L≥Σ_(j=0)^(k−1) ceil((q/8)/2^j) comes from deleting the support of a minimum-weight word: the residual dimension drops by one, and between the two representatives of any other residual word at least one uses at most half the deleted support. Iterate. This is distinct from the older [divisible-code length-semigroup test](https://arxiv.org/pdf/1707.00650), which can reject lengths without a rank constraint. At the first surviving 16,384-row total the code has rank at least eight and length at least 4,080, hence D≥1,020. The coupled rectangle inequality bounds D≤1,779. The coding check diagnoses that survivor; the numerical lower floor here already follows from the coupled rectangle budgets.

## Replay

This includes Shannon’s published signed caps unchanged. The rest scans candidate totals and uses the same vector of high loads in the internal, transverse and Walsh checks.

```js

const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}

function coupled(q,H,B){
 const f=model(Math.log2(q)).f;const tab=Array.from({length:q/2+1},(_,i)=>f(i));const G=m=>tab[m], P=(u,m)=>2*m*(q-2*m)*(q-u)/(4*q);
 const out=[];
 for(let M=4*H;M<=B;M+=2){
  const band=[], lim=Math.min(q/2,M-4*H);
  for(let m=0;m<=lim;m++)if(G(m)<=M){if(band.at(-1)?.[1]===m-1)band.at(-1)[1]=m;else band.push([m,m]);}
  if(band.length===1&&(q-1)*band[0][1]<M)continue;
  if(band.length!==2){out.push({M,band,why:"band"});continue;}
  const low=band[0][1],h=band[1][1],lo=band[1][0];
  if((q-1)*low>=M||2*lo-q/2<=low){out.push({M,band,why:"closure"});continue;}
  for(let u=2;u<=q;u*=2){const b=u-1;if(h*b+low*(q-1-b)<M||lo*b>M)continue;
   let l=lo;
   for(;;){const L=l,max=Math.min(low*(q-u),M-b*l);while(l<=h&&P(u,l)>max)l++;if(l===L||l>h)break;}
   if(l>h)continue;
   const N=q*(q/u-1);
   const J=X=>{const k=Math.floor(2*X/N);return k*(2*X-N*(k+1)/2);};
   const X0=M-b*h,p=P(u,h);
   if(X0<0){out.push({M,u,why:'negative base'});continue;}
   const sig=(q-u)/(2*q)*(2*(h+l)-q);
   if(sig<=b){const P0=Math.min(p,P(u,l)),F0=Math.min(b*l+P(u,l),b*h+p);if(F0+J(Math.max(Math.ceil(P0),X0))/b<=M)out.push({M,u,why:"slope"});continue;}
   const rhs=b*(X0-p)-J(X0);
   if(rhs<0)continue;
   let a=0,c=Math.min(b*(h-l),Math.floor(rhs/(sig-b)))+1;
   while(a+1<c){const d=(a+c)>>1;if((sig-b)*d+J(X0+d)-J(X0)<=rhs)a=d;else c=d;}
   // Use the full half-code cap, not the cap from the fiber graph, in the code calculation.
   if(h!==M-4*H){out.push({M,u,why:"half cap"});continue;}
   let v=0,z=M+h;while(z%2===0&&z){v++;z/=2;}
   const k=Math.max(0,Math.log2(u)-v);
   const w=q/8;let g=0;for(let j=0;j<k;j++)g+=Math.ceil(w/(2**j));
   if((q/(4*u))*a<g)continue;
   out.push({M,u,l,h,a,k,g});
  }
 }
 return out;
}
const r=coupled(16384,4190456,16769024);if(r[0]?.M!==16768582||r[0]?.a!==1779||r[0]?.k!==8||r.length!==222||r.some(x=>x.u!==1024||x.why))throw Error(JSON.stringify(r.slice(0,10)));
console.log(r[0],r.at(-1),r.length);
```
