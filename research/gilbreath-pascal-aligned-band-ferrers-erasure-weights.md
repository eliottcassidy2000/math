# Closed relative Pascal erasure weights on aligned Ferrers bands

The [relative footprint theorem](https://github.com/eliottcassidy2000/math/blob/77c7c0b54966b61e0e611099b3c1a4364b661faa/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md) gives the exact relative weight as a minimum union over Pascal masks. For an aligned band of cutoffs, the whole hierarchy has a **closed form**, even for a non-prefix Ferrers observation domain.

Let p be prime, B=p^b, and write each observation address as hB+j, 0≤j<B. In high block h keep the low prefix 0≤j<l_h. Assume the resulting finite set Ω is downward closed in the digitwise p-order (equivalently h'≼h implies l_(h')≥l_h). Let high block a be full, and isolate the band I=[aB,(a+1)B) between the leading Pascal codes defined by these two numerical cutoffs on Ω. For 0≤r≤B the primal and dual relative weights are

```
d_r = Σ_(h ⪰ a) max(0, r + l_h − B),
d_r^dual = r · ∏_i (1+a_i),
```

where a_i are the digits of a. In the ordinary shortened prefix Ω=[0,L), this becomes

```
d_r = r · #{h < floor(L/B) : h ⪰ a}
      + 1_(floor(L/B) ⪰ a) max(0, r + (L mod B) − B).
```

Choosing the same highest r low indices attains every summand simultaneously. For L=7,B=4,a=0 the primal table is 1,3,5,7 and the dual is 1,2,3,4. At L=15,B=4,a=1 the tables are 1,3,5,7 and 2,4,6,8; the incomplete high block contributes to the primal only. The whole answer is linear in the number of high blocks for a requested r; the sorted breakpoints l_h give the whole hierarchy without subset search.

## From the footprint to the formula

Both footprint arguments extend from numerical prefixes to digitwise downsets. A binomial monomial indexed outside Ω vanishes on Ω. The allowed monomials form a triangular basis in numeric order. For an r-space disjoint from the earlier code, its echelon leading indices are r distinct t in I. Multiplying a lead vector by the monomial of digitwise difference u−t for each u⪰t in Ω, and reducing x_i^p=x_i, supplies independent supported vectors with leads u. This reproduces the footprint lower bound, with equality for the span of the Pascal columns.

For the dual, restrict the inverse Pascal entries (−1)^(t−j)binom(t,j) to Ω. This is still the inverse: every intermediate index which contributes is digitwise at most the row index and hence lies in Ω. Reflect into a sufficiently large complete p-adic box. The dual rows become signed binomial columns on the reflected up-set, all vanishing on its omitted complement. The leading-index argument works there because multiplication preserves this vanishing; reversing restores downward supports in Ω. This is the same suffix reversal as in the ordinary shortened theorem, with the entire up-set retained instead of a numeric suffix.

Write each lead t as aB+s, and let U be the union of the upward low-digit supports of the r chosen s values. It contains at least r indices. Every eligible high block h⪰a sees exactly U intersected with its low prefix, so the support cost is at least max(0,r+l_h−B) there. The top r numerical low indices already form an up-set, and meet **every** low prefix in exactly the lower-bound number. For the dual, downward low supports contain at least r indices, and every h≼a is full by downward closure. The first r low indices form a down-set and attain r in every such block; the number of high indices h≼a is the stated digit product.

The two optima use opposite low-index boundaries. This is an observation result for a given run and cutoff pair, not a cap assertion on actual prime gaps.

## Exact small replay

```js
function pop(x){let v=0;for(;x;x&=x-1n)v++;return v;}
function le(p,x,y){for(;x;x=Math.floor(x/p),y=Math.floor(y/p))if(x%p>y%p)return false;return true;}
function run(p,L,B,a){
 const U=[],V=[],T=L%B,M=Math.floor(L/B);
 for(let t=a*B;t<(a+1)*B;t++){
  let u=0n,v=0n;
  for(let j=0;j<L;j++){if(le(p,t,j))u|=1n<<BigInt(j);if(le(p,j,t))v|=1n<<BigInt(j);}
  U.push(u);V.push(v);
 }
 const s=Array(B+1).fill(Infinity),b=s.slice();let x=0,y=0;
 function go(i,r,u,v){if(i===B){s[r]=Math.min(s[r],pop(u));b[r]=Math.min(b[r],pop(v));return;}
   go(i+1,r,u,v);go(i+1,r+1,u|U[i],v|V[i]);
 }
 go(0,0,0n,0n);
 for(let j=0;j<M;j++)x+=le(p,a,j);
 for(let j=0;j<=a;j++)y+=le(p,j,a);
 for(let r=0;r<=B;r++){
  if(s[r]!==x*r+(le(p,a,M)?Math.max(0,r-(B-T)):0)||b[r]!==y*r)throw Error([p,L,B,a,r,s,b]);
 }
}
let tests=0;
for(const [p,bases] of [[2,[1,2,4,8]],[3,[1,3,9]],[5,[1,5]]])for(const B of bases)
 for(let L=B;L<=45;L++)for(let a=0;(a+1)*B<=L;a++){run(p,L,B,a);tests++;}
if(tests!==4577)throw Error(tests);
function mask(p,B,H,a,L){
 const D=[];for(let h=0;h<H;h++)for(let j=0;j<L[h];j++)D.push(B*h+j);
 if(L[a]!==B)return;
 const is=D.every(j=>Array.from({length:j+1},(_,u)=>u).every(u=>!le(p,u,j)||D.includes(u)));
 if(!is)return;
 const U=[],V=[];
 for(let j=0;j<B;j++){
   let u=0n,v=0n;
   for(let z=0;z<D.length;z++){if(le(p,a*B+j,D[z]))u|=1n<<BigInt(z);if(le(p,D[z],a*B+j))v|=1n<<BigInt(z);}
   U.push(u);V.push(v);
 }
 const m=Array(B+1).fill(Infinity),n=m.slice();
 function go(i,r,u,v){if(i===B){m[r]=Math.min(m[r],pop(u));n[r]=Math.min(n[r],pop(v));return;}
    go(i+1,r,u,v);go(i+1,r+1,u|U[i],v|V[i]);
 }
 go(0,0,0n,0n);
 for(let r=0;r<=B;r++){
  const x=L.reduce((z,l,h)=>z+(le(p,a,h)?Math.max(0,r+l-B):0),0);
  const y=L.reduce((z,l,h)=>z+(le(p,h,a)?r:0),0);
  if(m[r]!==x||n[r]!==y)throw Error([p,B,L,a,r,m,n,x,y]);
 }
}
for(const [p,B,H] of [[2,4,4],[3,3,3],[3,3,4],[5,5,3]]){
 function make(L){if(L.length<H){for(let i=0;i<=B;i++)make([...L,i]);return;}for(let a=0;a<H;a++)mask(p,B,H,a,L);}
 make([]);
}

```
