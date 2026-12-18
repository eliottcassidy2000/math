# Multiplication labels on the radius-tip chord staircase

Use the [outer-chord tournament](https://github.com/eliottcassidy2000/math/blob/3f31d8ae/research/outer-chord-gauss-tournament-collatz-triangle-cutoff.md), not the different [rounded-octant Pell chord](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md). For i<j in {0,…,R}, reverse i→j exactly in the cap i+j>R, i²+j²≤R². Its reversal count is part of the exact Gauss disk identity; its directed triangles each have just the long arc reversed. We now attach the multiplication-table entry ij mod q to each reversed arc, and to each triangle via that same long arc. The result works for all integer q≥2, including the odd table sizes of the Collatz wedge.

## Exact shell readout

Sweep the diagonals s=i+j=R+1,…,floor(√2 R); denote their number by D. For s fixed, the smaller endpoint i is in the integer interval with endpoints
```
L = ceil((s − sqrt(2 R² − s²))/2),    U = floor((s−1)/2).
```
The square root and the ceiling can equivalently be evaluated with the integer floor square root. If the witness is an oriented triangle with fixed middle vertex t, replace U by
```
U_t = min(U, R−t, s−1−floor sqrt(R²−t²)).
```
Indeed the middle vertex conditions are floor sqrt(R²−j²)<t≤R−i, by the triangle law. The two extra bounds are these conditions solved for i with j=s−i. The bounds already imply i<t<j for a reversed arc, so no witnesses are lost or double-counted.

For a residue a modulo q, list the roots z of z(s−z)≡a mod q in one q-period. A root contributes floor((U−z)/q)−floor((L−1−z)/q), or the version with U_t. Empty intervals contribute zero. This is an exact arithmetic readout of the area and the triangle counts with the marked shell retained.

## Uniform discrepancy for edge labels and triangle labels

Write R_q(a) for the number of ordered residue pairs (u,v) such that uv=a modulo q. Each panel of q consecutive shells repeats the same total number R_q(a) of roots. In particular if a is a unit, R_q(a)=φ(q). For all labels, the appropriate main density is R_q(a)/q², not 1/q.

For either the whole cap or a fixed middle vertex, let ℓ_s be its interval length (zero when empty). It is nonincreasing: for s>R, the continuous lower endpoint has slope greater than 1, while every upper bound in the displayed minimum increases by at most one per integer step. Write A=max_s ℓ_s for the whole cap; it bounds every fixed-middle length too. Let ρ_s be the number of roots over shell s. Rounding the contributions of each root instead of reading exactly ℓ_s/q copies incurs at most Σ_sρ_s ≤ R_q(a)(floor(D/q)+1). The sums over any initial segment of the periodic sequence ρ_s−R_q(a)/q have absolute value at most R_q(a), by stripping complete periods. Summation by parts with the decreasing nonnegative lengths therefore costs at most A R_q(a)/q. Thus an unweighted count differs from area-count times R_q(a)/q² by at most
```
R_q(a) (floor(D/q) + 1 + A/q).
```
For the triangle count, sum the same bound over t=0,…,R. In particular, each *unit* entry has absolute discrepancy O(R+q) for reversed arcs and O(R(R+q)) for triangle incidences. This is a positional decomposition in the lattice cap, not a bound for Gauss's unmarked discrepancy.

## The mark is necessary

At R=12 the cap arcs (4,10) and (5,8) have the same *integer* product 40, but support respectively 2 and 0 directed triangles. Even knowing the exact diagonal is not enough if the product has been reduced: (2,11) and (4,9) both have sum 13 and product 1 mod 7, yet support 6 and 1 triangles. The square coordinate or its ordering information cannot be replaced by the multiplication-table value. This obstruction applies before asking for the stronger Chan–Pak Hamiltonian-path count. Moduli 3,7,15 may be read in the table convention of the signed Collatz rails; the calculation neither identifies those rails with this tournament nor certifies descent.

At R=1440 there are exactly **295,376** reversed arcs and **53,388,647** oriented triangles. The counts for individual unit labels range from 65,514 to 65,671 arcs and 11,821,936 to 11,898,078 triangles modulo 3; 36,013 to 36,364 arcs and 6,494,381 to 6,595,683 triangles modulo 7; 10,424 to 10,526 arcs and 1,872,438 to 1,903,176 triangles modulo 15. The exact formula below includes nonunits and compares against a direct arc sweep.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function test(R,q){
 const Z=()=>Array(q).fill(0),A=Z(),B=Z(),AA=Z(),BB=Z(),roots=[];
 for(let s=0;s<q;s++){let r=Array.from({length:q},()=>[]);for(let x=0;x<q;x++)r[(x*((s-x+q)%q))%q].push(x);roots.push(r);}
 const last=Math.floor(Math.sqrt(2*R*R)), sq=Array.from({length:R+1},(_,i)=>Math.floor(Math.sqrt(R*R-i*i)));
 function interval(s,t){const low=Math.ceil((s-Math.floor(Math.sqrt(2*R*R-s*s)))/2);let high=Math.floor((s-1)/2);if(t>=0)high=Math.min(high,R-t,s-1-sq[t]);return [low,high];}
 for(let s=R+1;s<=last;s++){
  const [lo,hi]=interval(s,-1);
  for(let x=lo;x<=hi;x++){let y=s-x,v=x*y%q;A[v]++;B[v]+=Math.max(0,R-x-sq[y]);}
  for(let t=-1;t<=R;t++){
   const [l,h]=interval(s,t);if(l>h)continue;const now=t<0?AA:BB;
   for(let a=0;a<q;a++)for(const z of roots[s%q][a])now[a]+=Math.floor((h-z)/q)-Math.floor((l-1-z)/q);
  }
 }
 if(String(A)!==String(AA)||String(B)!==String(BB))throw Error('readout');
 const sum=a=>a.reduce((x,y)=>x+y,0),E=sum(A),C=sum(B),rho=Z();for(let i=0;i<q;i++)for(let j=0;j<q;j++)rho[i*j%q]++;
 const maxL=Math.max(0,...Array.from({length:last-R},(_,j)=>{let [l,h]=interval(R+1+j,-1);return h-l+1;}));
 for(let k=0;k<q;k++){const n=rho[k],bd=n*(Math.floor((last-R)/q)+1+maxL/q);
  if(Math.abs(A[k]-n*E/(q*q))>bd+1e-8||Math.abs(B[k]-n*C/(q*q))>(R+1)*bd+1e-8)throw Error('discrepancy');
 }
 let U=[];A.forEach((_,a)=>{if(gcd(a,q)===1)U.push(a)});
 return {R,q,E,C,rho,A,B,Aunit:U.map(u=>A[u]),Bunit:U.map(u=>B[u])};
}
for (let r=1;r<=35;r++)for (let q=3;q<=15;q+=2)test(r,q);
const out=[3,7,15,45,63].map(q=>test(1440,q));
console.log(out.map(({R,q,E,C,rho,A,B,Aunit,Bunit})=>({R,q,E,C,zero:[A[0],B[0]],counts:q<=15?[A,B]:null,unitA:[Math.min(...Aunit),Math.max(...Aunit)],unitB:[Math.min(...Bunit),Math.max(...Bunit)]})));
```
