# Mirror-sign coefficients are alternating path forests

Status: PROVED for the coefficient formula; FINITE-EXACT for the seven-pair spectrum. This does not settle unrestricted Chan–Pak.

[Riemann's owner tournament](riemann-chan-pak-mirror-path-owner-tournament.md) reads parity from a half-order's bit constraints. [Littlewood's sharp minimum](littlewood-chan-pak-exact-owner-lift-minimum-mirror-count.md) is the number of Hamilton paths of the owner tournament; the independent-sign mean is m!. The [cyclic-shore census](chan-pak-sevenfold-mirror-spectrum-all-cross-masks.md) varies both signs and owner type. Here we separate those two effects: keep one owner tournament fixed and vary its signs.

## Full Fourier support

Use m mirror pairs; label the two representatives of each by spins x_i in {+1,−1}. For i<j choose a sign z_ij, and let i→j in the lifted tournament iff z_ij x_o=+1, with o the owner of {i,j}. Reversing the direction negates the expression. The internal arc is legal from the representative with t_i x_i=+1. All these choices give a tournament with an involutive converse symmetry, which negates every spin. Swapping the two labels of pair i changes its internal sign and all the signs it owns, so t_i=+1 is a unique normalization.

The number F of literally mirror-fixed directed Hamilton paths is a polynomial in z and t. To get its Fourier coefficients, fix an order of the m pairs and expand the product of m arc indicators (adjacent pairs and the final seam), then sum over all 2^m spin assignments. The denominators 2^m cancel. A chosen subset of indicators survives only if the owner occurs an even number of times at every vertex, counting the seam as an additional use of the last pair. The selected edges must form a spanning linear forest, padding with isolated vertices. Different supports have different monomials.

More precisely, write k for the selected edges and c for the number of nontrivial components:
* **No seam:** every nontrivial component must have even length. Its arrows in the owner tournament must point outwards from the alternating internal owners of degree two. The coefficient has magnitude 2^c (m−k)!.
* **A seam at v:** the component of v must be an odd path with v at an endpoint. The seam endpoint owns its edge, and the remaining owners on that path alternate, each owning two edges. All other components obey the even condition above. The magnitude is 2^(c−1) (m−k−1)!.

All other coefficients vanish. Indeed, a leaf without a seam cannot own its edge, and an interior vertex must own either zero or both edges. This propagates the orientation down each path. To complete to a total order, treat components as blocks. Unpinned blocks can be reversed, with no change of coefficient sign because their lengths are even; a seam pins one block, oriented with v last, and puts that block last. Thus there is no cancellation, and the sign of any completion is the coefficient sign. After seam normalization no distinct nonzero terms merge, because the forest already tells which vertex, if any, has odd owner multiplicity.

In particular for m≥2 the one-edge coefficients after normalization have magnitude (m−2)!, one for each owner edge (its owner provides the seam). The two-edge coefficients have magnitude 2(m−2)! and correspond exactly to outward forks in the owner tournament. Hence under uniform independent edge signs,
```
Var F >= ((m−2)!)² [ binom(m,2) + 4 sum_v binom(outdeg(v),2) ].
```
The bound is the exact combined energy in degrees one and two, not generally the full variance. The higher terms retain alternating paths and seam placement. The full Hamilton-path count also needs nonfixed paths; this polynomial does not encode them.

## All 2^21 signings of the Paley witness's owner tournament

The owner tournament of the Paley mask {0,1} has degree list (2,3,3,4,1,3,5), and 67 Hamilton paths. At fixed owner there are 2^21 normalized signings, counted as labelled boards (not modulo automorphisms). Their mirror counts have 3,891 distinct values, mean 5,040 and variance 1,858,671. The minimum 67 occurs once and the maximum **8,063** occurs twice. The two maxima have different **full** directed Hamilton-path counts, 24,527,393 and 24,565,545. So neither the owner tournament nor its exact mirror-fixed count together determine the full count. The maximum 8,085 in the independent cyclic-shore census is not a contradiction: that sweep can leave this owner tournament.

Replay: save as a .js file and run with Node. The order expansion enumerates the Fourier coefficients independently of the forest classification, and the transform evaluates every signing. An ordinary subset DP checks the full counts for the extremal signings.

```js
function spectrum(m,owner){
 const es=Array.from({length:m},()=>[]);let E=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)es[i][j]=es[j][i]=1<<E++;
 const a=new Int32Array(1<<E), P=[];
 function perm(seen){
  if(P.length<m){for(let i=0;i<m;i++)if(!(seen>>i&1)){P.push(i);perm(seen|1<<i);P.pop()}return}
  const last=1<<P[m-1];
  function sub(i,k,par,sgn){
   if(i===m-1){if(par===0||par===last)a[k]+=sgn;return}
   const x=P[i],y=P[i+1];
   sub(i+1,k,par,sgn);
   sub(i+1,k|es[x][y],par^(1<<owner(x,y)), x<y?sgn:-sgn);
  }
  sub(0,0,0,1);
 }
 perm(0);
 const coeff=a.slice();
 for(let h=1;h<a.length;h*=2)for(let j=0;j<a.length;j+=2*h)for(let k=j;k<j+h;k++){
   const x=a[k],y=a[k+h];a[k]=x+y;a[k+h]=x-y;
 }
 return {a,coeff,es};
}
const U=(x,y)=>{
 const arc=(i,s,j,t)=>{
  const a=s?7+(7-i)%7:i,b=t?7+(7-j)%7:j,d=(b%7-a%7+7)%7;
  if(s===t)return [1,2,4].includes(d);
  return !s?d===0||d===1:!([0,1].includes((7-d)%7));
 };
 return arc(x,0,y,0)===arc(x,1,y,0)?y:x;
};
const {a,coeff,es}=spectrum(7,U);
const masks={};let max=0,min=1e9;for(const v of a){if(v>max)max=v;if(v<min)min=v}
function whole(q){
 const n=14, lim=1<<n, dp=new Float64Array(n*lim);
 function dir(v,w){
  const i=v>>1,j=w>>1;
  if(i===j)return v<w;
  const sx=(q&es[i][j])? -1:1;
  return (i<j?1:-1)*sx*((U(i,j)===i?v:w)&1?-1:1)>0;
 }
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<lim;s++)for(let i=0;i<n;i++)if(dp[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&dir(i,j))dp[(s|1<<j)*n+j]+=dp[s*n+i];
 return dp.slice((lim-1)*n).reduce((x,y)=>x+y,0);
}
const out=[];for(let q=0;q<a.length;q++)if(a[q]===min||a[q]===max)out.push([q,a[q],whole(q)]);
if(JSON.stringify(out)!=="[[104176,8063,24527393],[627635,8063,24565545],[1928427,67,4489]]")throw Error("extrema");
if(new Set(a).size!==3891||a.reduce((s,x)=>s+x,0)!==5040*a.length)throw Error("spectrum");
if(coeff.reduce((s,x,i)=>s+(i?x*x:0),0)!==1858671)throw Error("variance");
console.log(out);

```
