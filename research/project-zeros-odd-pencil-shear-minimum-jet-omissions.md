
# How many cubic jets must an equivariant section actually omit?

The [bad-tangent census](https://github.com/eliottcassidy2000/abstract-structures/blob/27c83f2dd51d28d7d7821dea14b178e9ec80e6ac/concepts/ramified-frobenius/odd-sylow-shear-bad-tangent-census.md) excludes an entire tangent when two internal blocks force different colors. We instead preserve **all** dual-number tangents, permit omitting individual cubic jets, and ask for the largest joint-group-and-shear invariant domain on which a section compatible with reduction exists. On the 13-vertex board over F₃, the exact minimum omission is **2,013,157,736,036,568 = 88·3²⁸ of the 3¹²⁸ cubic jets** at zero base point. This fraction is 88/3¹⁰⁰. This counts missing input jets, not the number of arrows on which a section defined everywhere must fail to commute.

## Each individual jet can force only one normalization

Use the same odd-prime projective-line board. There are b=p+1 blocks with p unmarked vertices each, G=F_p², and block H is acted on through G/H. Let E=binom(pb,2) be the number of edges not involving the marked point, W the zero-edge-total subspace, J all ones, Q=W/⟨J⟩. Write a jet as (q,r) in Q², with shear r↦r+q. A common lift D(q) of its tangent is forced by any relation (g−1)r=a q with a≠0: the choice must be a⁻¹(g−1)R for a lift R of r. As shown in the tangent census, different colors can only occur above G-invariant q; its lifts are then all G-invariant. For such q fix one lift U.

If the same jet has two independent triggering motions, each (g−1)R lies in ⟨U,J⟩. Because that space is pointwise fixed, the displacement on all of G is of the form Λ(g)U+Γ(g)J for linear forms Λ,Γ. Whenever Λ(g)=0, the motion fixes an edge on its own block, which forces Γ(g)=0. Since Λ is nonzero, Γ is proportional to Λ. Thus both motions force the same normalization and every direction outside ker Λ is triggered, all with the same color. In particular **different colors never collide on the same jet**, even though they can obstruct a common tangent choice.

## Sharp per-tangent and total price

Let F=binom(p,2) be the number of edges fixed by a nonidentity motion. It has F+(E−F)/p edge orbits, and the total-zero equation removes one invariant dimension (fixed edges exist). Quotienting by J removes another. For every triggering direction and fixed a≠0, the solutions for r form a coset of that same fixed space in Q. The tangent census ensures existence exactly for a monochromatic block of the designated color. Consequently one such direction forces its color on exactly
```
R = (p−1) p^(F+(E−F)/p−2)
```
second coefficients.

Above a bad tangent let m_v be the number of monochromatic blocks of color v, M=Σ_v m_v. If m_v<p, its m_v direction sets are disjoint by the previous argument (overlap would trigger p directions). If m_v=p, its union is at least R and is at least as large as the only other color, whose multiplicity is one. Thus a color of greatest multiplicity always minimizes deletions, and its competitors have disjoint direction sets. The exact per-tangent price is `(M−max_v m_v)R`.

Choose the largest-color normalization over each invariant bad tangent, breaking ties arbitrarily, and omit just the jets whose forced tangent disagrees. Those fibers are unions of joint G/shear orbits. For good tangents keep the original simultaneous section. For the surviving jets over each bad tangent, lift one representative per joint orbit with the prescribed tangent and extend by transport. A stabilizer with nonzero shear fixes the lift by the forcing rule; a zero-shear stabilizer fixes it because its motion fixes an edge. Thus the count both obstructs larger domains and is attainable with a single reduction-compatible section.

For general p, sum the displayed price over internal color occupancy vectors. For m_v≥0 and h=b−Σm_v≥0, the number of internal words is `b!/(h!∏m_v!) · (p^((p−1)/2)−p)^h`; the cross blocks and global shift multiply by p^(binom(b,2)−1). For p=3 the bad histogram types [3,1], [2,2], [2,1,1] have respectively 8,6,12 normalized color patterns before the 3⁶ cross-block choices. Their weighted sum is 44, and R=2·3²², giving the stated total. At p=5 the sum of per-tangent minority multiplicities is 522,162,597,656,250,000 and R=4·5⁹³.

The relevant dictionary distinguishes an invariant first-order class, a direction forcing one lift, and one joint jet selecting several directions: the latter is a compatibility question, not equivalent to discarding all input data over a bad tangent. This is a finite characteristic model of reduction and one shear, not a mixed-characteristic shtuka or infinitesimal gluing for all test rings.

## Exact checks

The following occupancy count uses integers only.
```js
console.log((() => {
function census(p){const b=p+1,d=(p-1)/2,c=b*(b-1)/2,E=p*b*(p*b-1)/2,F=p*(p-1)/2,A=BigInt(p)**BigInt(d)-BigInt(p),D=BigInt(p);let N=0n,W=0n;
const fact=[1n];for(let i=1;i<=b;i++)fact[i]=fact[i-1]*BigInt(i);
function rec(i,left,M,peak,den){
 if(i===p){const w=fact[b]/(den*fact[left])*A**BigInt(left);if(M>peak){N+=w;W+=w*BigInt(M-peak);}return;}
 for(let j=0;j<=left;j++)rec(i+1,left-j,M+j,Math.max(peak,j),den*fact[j]);
}rec(0,b,0,0,1n);
const R=(D-1n)*D**BigInt(F+(E-F)/p-2),s=D**BigInt(c-1);
return {N:String(N*s),W:String(W*s),R:String(R),minimal:String(W*s*R),exp:F+(E-F)/p-2,dim:E-2};}
return [3,5,7].map(census);
})());
```
An independent row-reduction check over F₃ imposes the forcing equations on the 66 edge values with the total-zero condition. Each single direction gives dimension 23 before quotienting. A pair of directions is consistent only among the majority triple of a [3,1] tangent, with exactly two nonzero scalar pairs and dimension 10 before quotienting.
```js
console.log((() => {
const p=3,dirs=[[1,0],[0,1],[1,1],[1,2]],mod=x=>(x%p+p)%p;
const E=[];for(let u=0;u<12;u++)for(let v=u+1;v<12;v++)E.push([u,v]);
const ids=new Map(E.map(([u,v],i)=>[12*u+v,i]));
const maps=dirs.map(([a,b])=>{
 const g=u=>3*Math.floor(u/3)+mod(u%3+a*dirs[Math.floor(u/3)][1]-b*dirs[Math.floor(u/3)][0]);
 return E.map(([x,y])=>{const u=g(x),v=g(y);return ids.get(12*Math.min(u,v)+Math.max(u,v));});
});
function solve(colors,ineq){
 const M=[Array(67).fill(1)];M[0][66]=0;
 for(const [j,a] of ineq)for(let i=0;i<66;i++){
  const row=Array(67).fill(0);row[maps[j][i]]++;row[i]--;
  const [u,v]=E[i],h=u/3|0,k=v/3|0,D=h===k?colors[h]:mod(h+k+1);
  row[66]=a*(D-colors[j]);M.push(row.map(mod));
 }
 let r=0;for(let j=0;j<66;j++){
  let k=r;while(k<M.length&&!M[k][j])k++;
  if(k===M.length)continue;
  [M[k],M[r]]=[M[r],M[k]];const f=M[r][j];for(let i=r+1;i<M.length;i++)if(M[i][j]){
   const a=M[i][j]*f;for(let u=j;u<=66;u++)M[i][u]=mod(M[i][u]-a*M[r][u]);
  }r++;
 }
 for(let i=r;i<M.length;i++)if(M[i][66])return null;
 return 66-r;
}
const out=[];
for(const C of [[0,0,0,1],[0,0,1,1],[0,0,1,2]]){
 const one=dirs.map((_,j)=>solve(C,[[j,1]]));
 const pairs=[];for(let j=0;j<4;j++)for(let k=j+1;k<4;k++){
  let yes=[];for(let a=1;a<p;a++)for(let b=1;b<p;b++){const r=solve(C,[[j,a],[k,b]]);if(r!==null)yes.push([a,b,r]);}if(yes.length)pairs.push([j,k,yes]);
 }
 out.push([C,one,pairs]);
}
return out;
})());
```
