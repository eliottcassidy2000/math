# The near-ceiling marked tail for the positive eight-gap plateau

The [exact eight-gap ceiling](https://github.com/eliottcassidy2000/math/blob/7b0062eb3d1feaf0507d8286df272617fd8c46cb/research/gilbreath-positive-eight-gap-exact-next-prime-cutoff.md) is 4p−2 half-gaps when p≥11 is a prime missing from the period advance. At exact equality the [phase density](https://github.com/eliottcassidy2000/math/blob/14d9e3eebe7c954b6b7c099a1c02c051b2af2b03/research/gilbreath-eight-gap-antipodal-extremal-phase-density.md) is 1/(48p)+O(p⁻²) at each of the two eligible physical phases. For a desired length 4p−2−s with 0≤s≤p, fix its physical starting phase f∈Z/8 and define

    A_f(s)=#{0≤j≤s : j+2≡f mod 8}+#{0≤j≤s : j+6≡f mod 8}.

Among the p³ normalized shape-and-start residue choices, the exact count is

    (p²/48) A_f(s) + O(p (s+1)²),

with absolute implied constant. In particular for s→∞ and s=o(p), every fixed phase has density asymptotic to **s/(192p)**. This is linear slack, not the high power of slack in the [generic parity-balanced model](https://github.com/eliottcassidy2000/abstract-structures/blob/4e26799d53f252b9cdd58079db0890fc3d64b7e6/abstract-concepts/gilbreath-even-period-marked-phase-binomial-tail.md), whose ceiling belongs to a different, larger phase family.

## Exact-maximizing shape contribution

Use the eight hit positions f_i in cyclic order of indices viewed modulo 8p, not necessarily the sorted circular order; the antipodal hits are f₁ and f₅. A gap of size 4p must be bounded by these two hits because no empty gap contains a hit, and a semicircle can contain both antipodes only at its ends. Such a gap is unique when it occurs (the other six hits are distinct). The phase-density theorem counts p²/48+O(p) shapes for each orientation of the maximal gap. Starting 1+j endpoints after its left hit, for any 0≤j≤s, gives a window of the requested length. The two possible left-hit labels yield exactly A_f(s) placements of the marked physical phase. At a fixed marked phase each of those placements corresponds to one start residue, since changing the start residue translates all hits by a multiple of eight, bijectively. These shapes give (p²/48) A_f(s)+O(p(s+1)) from their maximal gaps alone.

## Every extra shape lies in a thin marked strip

Any other contributing gap has size G∈[4p−s,4p). It is contained in one of the semicircles between the antipodes. Its endpoints occupy positions at total distance at most s from the two ends of that semicircle, and at least one of them is not an antipode. Thus at least one of the six non-antipodal hits lies at circular distance at most s from one of the two antipodes. For each such label i the residue of f_i−f₁ modulo p is a nonconstant affine function of the two shape residues x,a, with fixed nonzero period parameter L. The coefficient pair is nonzero: in the normalized variables of the phase-density theorem the respective linear parts are X, X+2A, 2X+3A, X+2A, X, 2X+A. For one i the strip projects to O(s+1) possible residues modulo p. Each such residue has p preimages, so the six strips cover O(p(s+1)) shapes. Each contributing gap contains at most s+1 possible starts, and there are only eight gaps. This bounds all the extra contributions, including any second near-maximal gap of an otherwise extremal shape, by O(p(s+1)²). Finally A_f(s)=(s+1)/4+O(1).

There is no probability statement about primes here. The result retains the starting mark, like the [marked path and jet comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md): a long allowed gap alone does not say how many physical starts fit.

```js
const mod=(a,p)=>(a%p+p)%p;
function hh(p,x,a){
 const b=mod(1-2*x-2*a,p),g=[x,x+b,x+a+b,x+a,x+2*a,x+2*a+b,x+a+b,x+a], k=Array.from({length:p},(_,i)=>i).find(i=>4*i%p===1);
 let z=0;return g.map((h,i)=>{const f=8*mod(-z*k,p)+i;z=mod(z+h,p);return f;});
}

function check(p,s){
 let M=Array(8).fill(0),N=Array(8).fill(0),E=0;
 for(let x=0;x<p;x++)for(let a=0;a<p;a++){
  const f=hh(p,x,a), h=f.slice().sort((a,b)=>a-b);
  const near=f.some((v,i)=>i!==1&&i!==5&&[0,4*p].some(k=>Math.min(mod(v-f[1]-k,8*p),mod(f[1]+k-v,8*p))<=s));
  let extra=false;
  for(let i=0;i<8;i++){
   const G=(h[i+1]??h[0]+8*p)-h[i];
   for(let j=0;j<=G-4*p+s;j++){
    const phase=mod(h[i]+1+j,8);M[phase]++;
    if(G===4*p)N[phase]++;else extra=true;
   }
  }
  if(extra&&!near)throw Error('unmarked exception');
  if(near)E++;
 }
 for(let f=0;f<8;f++)
  if(M[f]-N[f]>8*(1+Math.floor(s/8))*E)throw Error('exception count');
 return M;
}
for(const p of [11,13,29,67])for(const s of [0,1,2,5,7,11,17])check(p,s);
```
