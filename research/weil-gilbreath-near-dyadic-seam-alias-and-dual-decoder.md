# The near-dyadic Pascal seam folds to its smallest enclosing octave

Fix Euclid's [weighted restarted Pascal decoder](https://github.com/eliottcassidy2000/math/blob/a6efac433e0f71c5a1363a280dc79bed5bebceda/research/euclid-gilbreath-near-dyadic-distance-path-syndrome.md), where the distance is j=M−c for M dyadic, 1≤c≤M, the source syndrome has s bits, and the physical report has s+j nonnegative weights. The existing path reduction leaves a seam of h=min(c,s) syndrome bits on up to M path toggles. The seam can be reduced before the exponential step:

* Put d equal to the smallest power of two ≥c. Paths with the same residue mod d enter the seam identically, regardless of the physical weights. Replace each family by two costs, one for even and one for odd toggle parity.
* The folded problem splits into g=2^v₂(c) independent lanes. A lane has v=d/g variables and h_i source equations, where h_i is the number of indices of the first h congruent to that lane. Its exponential factor is at most **2^min(h_i,v−h_i)**, apart from polynomial work. In particular, if s≥c the exponent is min(c,d−c)/g. At c=511 and s≥511, only **two** free assignments need checking, versus a direct 511-bit syndrome table. At c=384 the 128 lanes each have four variables and one free bit.

## Proof

Keep the independent residue paths mod M and their pairwise affine constraints from Euclid. Set each initial bit to zero for the base assignment. The first h source equations use physical positions ≤h−1+j≤M−1, where that base is zero. Thus their residual target is just the first h given bits. In the first M positions the toggles are the path initial values themselves; a nonexistent initial position may be padded by a forced zero.

Over F₂, factors `(1+X)^(d−c)` and `(1+X)^(M−d)=Σ_{k=0}^{M/d−1}X^(kd)` multiply to `(1+X)^j`. The small factor has degree d−c<d. In a cyclic M-word the product coefficient at any index therefore depends only on its residue mod d and equals the corresponding coefficient of the small factor. Use cyclic indices for this assertion without changing the first h outputs: the last possible physical index r+j is <M, so no nonzero term of the original product wraps. This proves both the identical contribution of aliased paths and the folded constraint formula: with u the d group parities, the first h equations are the forward (d−c)-th differences of u, read cyclically.

For each group collapse its path costs via two-state min-plus parity convolution. In detail, for current costs (E,O) and path costs (p₀,p₁), use (min(E+p₀,O+p₁), min(E+p₁,O+p₀)). This preserves all information needed by the seam, including arbitrary distinct physical costs. Groups with no paths cost zero at parity zero and infinity at parity one.

Because d−c is divisible by g, the difference operator is an ordinary (d−c)/g-th difference on each residue lane. Set a=(d−c)/g. No lane equation wraps, since h_i+a≤v. Its leading pivot is at position i+a for equation i. Either maintain h_i syndrome bits with the two-choice min-plus update, or enumerate the v−h_i free variables (first a and last v−h_i−a) and solve all h_i pivots in ascending order. The exact weighted minimum is the sum of the lane minima.

## Scope and archive links

This is a local weighted optimization, not a claim to cool more appended half-gaps or settle any infinite prime-gap bound. The [repeated Pascal window](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-repeated-window-pair-covering-radius.md) supplies the related warning: equal signatures do not mean equal physical costs. [Riesel guard signatures](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md) suggest quotienting a set only by reports that are truly identical; here the fiber retains a parity cost, not simply its size. [Named Pell quota labels](https://github.com/eliottcassidy2000/math/blob/69575f0c9093f5558806e26beadb4445cb6c59e3/research/weil-erdos367-pell-wing-logarithmic-quota-cutoff.md) illustrate the opposite case: merging labels with individually required quotas would lose the actual stopping rule.

## Replay

All 15,810 original small weighted syndromes were rechecked against direct weighted minimization on the uncompressed original Pascal columns. The small replay is bit-packed; no bound on M or c is implicit in the proof.

```js


const bit=(n,k)=>k>=0&&k<=n&&(k&~n)===0;
function brute(M,c,s,w){const j=M-c,T=j+s,L=1<<s;let v=new Float64Array(L).fill(Infinity);v[0]=0;
 for(let i=0;i<T;i++){let a=0;for(let r=0;r<s;r++)if(bit(j,i-r))a|=1<<r;let q=v.slice();for(let k=0;k<L;k++)q[k]=Math.min(v[k],v[k^a]+w[i]);v=q;}return v;
}

function faster(M,c,z,w){
 const s=z.length,j=M-c,T=s+j,h=Math.min(c,s);
 let d=1;while(d<c)d*=2;
 const g=c&-c; 
 const D=new Uint8Array(T),x=new Uint8Array(T),n=Math.min(M,T);
 const B=new Float64Array(n),C=new Float64Array(n);
 for(let r=c;r<s;r++){let v=0;for(let k=0;k<=c;k++)if(bit(c,k))v^=z[r-k];D[r-c]=v;}
 const t=z.slice(0,h);
 for(let i=0;i<T;i++){
  const q=i%M;
  if(i>=M)x[i]=x[i-M]^D[i-M];
  if(x[i])B[q]+=w[i];
  else C[q]+=w[i];
 }
 const P=new Float64Array(d), Q=new Float64Array(d).fill(Infinity);
 for(let i=0;i<n;i++){let a=i%d,p=P[a],q=Q[a];P[a]=Math.min(p+B[i],q+C[i]);Q[a]=Math.min(p+C[i],q+B[i]);}
 const a=(d-c)/g, v=d/g;
 let result=0;
 for(let ch=0;ch<g;ch++){
  let hch=0;while(ch+hch*g<h)hch++;
  let best=Infinity;
  if(hch<=v-hch){
   const U=1<<hch;let aim=0;for(let i=0;i<hch;i++)aim|=t[ch+i*g]<<i;
   let S=new Float64Array(U).fill(Infinity);S[0]=0;
   for(let i=0;i<v;i++){
     let mask=0;for(let k=0;k<hch;k++)if(bit(a,(i-k+v)%v))mask|=1<<k;
     const R=S.slice();for(let z=0;z<U;z++)R[z]=Math.min(S[z]+P[ch+i*g],S[z^mask]+Q[ch+i*g]);S=R;
   }
   best=S[aim];
  }else{
   // free boundary: indices hch..v-1, determine rows hch-1..0;
   // a>v-hch can wrap, use ascending forward at pivot a (no wrap since hch+a<=v).
   const fr=v-hch;
   for(let k=0;k<(1<<fr);k++){
      let y=new Uint8Array(v);
      for(let i=0;i<a;i++)y[i]=k>>i&1;
      for(let i=hch+a;i<v;i++)y[i]=k>>(i-hch)&1;
      for(let i=0;i<hch;i++){
        let u=t[ch+i*g];for(let m=0;m<a;m++)if(bit(a,m))u^=y[i+m];y[i+a]=u;
      }
      let cost=0;for(let i=0;i<v;i++)cost+=(y[i]?Q:P)[ch+i*g];
      best=Math.min(best,cost);
   }
  }
  result+=best;
 }
 return result;
}
let checked=0;for(const M of [1,2,4,8,16])for(let c=1;c<=M;c++)for(let s=1;s<=8;s++){
 const w=Array.from({length:M-c+s},(_,i)=>(7*i*i+2*c*i+3*s+1)%11);
 const v=brute(M,c,s,w);for(let z=0;z<v.length;z++){
  const bits=Array.from({length:s},(_,i)=>z>>i&1);
  if(faster(M,c,bits,w)!==v[z])throw Error([M,c,s,z]);checked++;
 }
}

if(checked!==15810)throw Error(checked);

```
