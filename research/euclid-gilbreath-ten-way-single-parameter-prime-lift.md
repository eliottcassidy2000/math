# One admissible 270-tuple for the ten-way history switch

The [ten-way fourth-row fiber](https://github.com/eliottcassidy2000/math/blob/2b52773bd117b43f8290c33a7b1f2aa1b7c62331/research/euclid-gilbreath-five-way-history-switch-ten-tapes.md) has a single-parameter prime lift, in the style of the [checkerboard prime rectangle](https://github.com/eliottcassidy2000/math/blob/bfa96556df5e5f5fc9c97b8abbb832aa0c479d46/research/lagrange-gilbreath-checkerboard-single-parameter-prime-rectangle.md). The two histories and five core paths give ten addresses (h,x,y,z). Each branch retains 27 sites. Their 270 translated linear forms are simultaneously admissible and all skipped sites are guarded. This is a conditional construction under Dickson, not a verified prime occurrence.

The 35-site unshifted envelope separates into nineteen fixed sites and sixteen moving sites. Full offsets of the two choices are:
```
x: {118}          or {114}
y: {160}          or {156}
z: {154,168,178}  or {126,136,150}
h: {48,70,88}     or {28,58,84}
```
These are four independent **membership formulas** on the ten permitted addresses; the bypass only occurs at x=y=0.

For every prime p≤270 choose its least permitted root residue globally, except force an odd root and preserve 958 mod 1155. The common envelope is admissible, so these choices exist. This guards every exterior even offset between 0 and 184 except 30. Each branch also omits eight moving offsets. Assign 271 to 30. Assign 277 and 281 to the x and y pairs, 283,293,307 to the z pairs, and 311,313,317 to the history pairs. Pair the sorted offsets shore-by-shore. At each dedicated prime, choose the residue opposite the offset omitted on that branch. All these primes exceed the complete diameter, so no selected site on that branch can collide with the omitted site.

## Additive roots and the joint admissibility proof

Let M be the product of the primes up to 270 and the nine new guards. For each p dividing M, the specified residue is either constant across all addresses or affine in exactly one of x,y,z,h. By CRT choose a base residue A and four shift residues D_j, 0≤D_j<M, so that A+Σ b_j D_j gives exactly that prescribed residue at every guard prime. Take actual shifts D_j+10·2^j M, j=0,1,2,3, without changing residues. Because the signed binary address difference is a nonzero integer, the actual roots are separated by at least 6M, so all ten blocks are disjoint and have 270 distinct retained forms.

On the parameter t the roots are A+Σ b_j(D_j+10·2^j M)+Mt. At each prime dividing M, each of the retained forms has a nonzero constant residue by construction. At every other prime the 270 forms cannot fill all residues since p>270. Thus the whole 270-tuple is admissible. Dickson's conjecture would yield simultaneously prime values, then the fixed guard bank makes every intermediate even-offset hole composite. The block roots are odd and odd offsets from those roots are automatically even. This lifts all ten fourth-row-equivalent consecutive-prime blocks at the same parameter value under the conjecture.

After these phases through 270 are fixed, **nine** fresh primes are also necessary, even without coordinate separation: each branch has nine unguarded holes and primes above 270 can guard at most one per branch.

## Literal check

```js
const hist=["849291324","269493324"];
const core=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const xcode=[3,1,4,2,0],T=[];
for(let h=0;h<2;h++)for(let i=0;i<5;i++){
 let s=0;T.push([8*h+xcode[i],[0,...Array.from("2163"+hist[h]+core[i],g=>s+=2*+g)]]);
}
const U=[...new Set(T.flatMap(t=>t[1]))].sort((a,b)=>a-b),P=[];
for(let p=2;p<=270;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const phase={};
for(let p of P){
 let R=Array.from({length:p},(_,i)=>i).filter(r=>U.every(x=>(r+x)%p));
 phase[p]=p===2?1:p<=11?958%p:R[0];if(!R.includes(phase[p]))throw Error("phase "+p);
}
const groups=[[[118],[114]],[[160],[156]],[[154,168,178],[126,136,150]],[[48,70,88],[28,58,84]]];
const bank=[[277],[281],[283,293,307],[311,313,317]];
if(U.length!==35||T.some(([,v])=>v.length!==27))throw Error("size");
for(let [b,v] of T){
 const r={...phase,271:241};
 for(let j=0;j<4;j++){
  const bit=b>>j&1;
  groups[j][bit].forEach(x=>{if(!v.includes(x))throw Error("chosen");});
  groups[j][1-bit].forEach((x,i)=>{if(v.includes(x))throw Error("omitted");r[bank[j][i]]=bank[j][i]-x;});
 }
 for(let x=0;x<=184;x+=2){const pass=Object.entries(r).every(([p,c])=>(x+c)%p);if(pass!==v.includes(x))throw Error("guard "+b+" "+x);}
}
```
