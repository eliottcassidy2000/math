# Keep the cooling phase through Gilbreath renewal

**Proved for the capped anchored certificate.** The sharp quantity to transfer between cohorts is the joint pair (phase, certified cold depth), not the maximum cold depth paired with every phase. On the genuine edge through **299,903**, with future half-gaps in [1,64], this moves the common cutoff for a 14+21 cohort from **2,851 to 2,800**, certifying all 35 ordered apices by the same pulse price. This is a two-stage comparison, not a new record for the total number of appends.

## The dependence and its exact continuation code

Use the [fixed-phase integer envelope](https://github.com/eliottcassidy2000/math/blob/631b02c8d10c2169eaaade94fbc732e6b405a7fe/research/erdos-gilbreath-fresh-diagonal-parity-linear-cooling.md) at the entrance D of the old binary suffix. For each entrance parity vector s of the first k appended edges, let C(s) be the depth certified by that envelope. Denote the kth appended edge parity word by Y_s. It is determined by s and the original boundary by Pascal XOR, even before it is cool; on the suffix from C(s) it is the actual integer edge. The ordinary shared [pulse theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) then applies to the next l regardless of their phases, because their integer heights at C(s) are still capped by H. Take the worst second cutoff over s only *after* using its own C(s). Compared with starting each scan at max C, this preserves all pulses available to an early-cooling phase. This is a proof by partition into cases, not a probe required of the future input.

For subsequent renewals there is no need to enumerate the newly added phases. When s is pinned and m further columns are present, a continuation word Z on the last of those m columns satisfies Delta^m Z=Y_s, where Delta is forward binary difference. At any common certified cutoff, its first m output bits can be set independently by the m newly appended entrance parities. At a fixed depth the simultaneous parity update is unit triangular, and the first m output bits recover those m state bits in reverse order by the triangular Pascal read. Each newly appended top value can realize either parity in [1,H]. Thus the feasible set is **exactly one affine fiber with homogeneous code of dimension m**, not dimension k+m. The homogeneous differences have period the least power of two at least m. Use the same [period-folded min-plus decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/45029df2b68d88129234201d866407a0dd70194f/abstract-concepts/gilbreath-nondyadic-ordered-pulse-reserve-min-plus.md), but driven by the pinned word Y_s instead of the original boundary. The earlier-depth dominance proof works *inside* each fiber. One can test later cohorts in parallel mathematical cases, then take a common maximum. This preserves the partial syndrome without a growing enumeration of all later phase combinations.

The local chart is the [marked four-vertex XOR tournament](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e), matching the [older K4/Walsh archive](https://github.com/eliottcassidy2000/math/blob/b1bcb365843af6d029680d287f1bc022c08ec09a/07-reflections/tetrahedral-k4-haar-xor-cycle-bridge-codex-20260816.md). At each update the two input marks retain 01 and 10 separately. These outputs give the respective discounts to the two height bounds; the XOR output alone cannot choose which bound to discount. The pinned newest-edge word is the resulting phase sidecar. This is a finite calculation, not a claim about unrooted tournament reconstruction.

## Losing the phase can waste arbitrarily many depths

For H=2, take one new edge followed by another, and old binary boundary 0^N 1 0^N 1 followed by enough bits. For odd entrance parity the first edge is already binary and begins with a pulse at time 0. For even parity the worst entrance is 2; its first certified cold depth is N+1 and at that depth it has a pulse. One pulse suffices to cool the next edge at cap 2, so the joint rule certifies both by N+2. A phase-blind renewal starting at N+1 cannot see a pulse for the odd case until time 2N+2 and finishes at 2N+3. The lost time N+1 is unbounded. This compares the two renewal rules, not possible hot apices.

## Genuine-prime checkpoint replay

Absolute depths, after the binary entrance depth 8. Integer cap 64 at all sites. Positive top gaps only. The latest common second cutoff is computed by a maximum over all 16,384 first phases, with exact pulse order and the ordinary width-21 sufficient price. The value is exact for these two certificates, not an optimal stopping time of the height dynamics. This does not bound the actual next prime gaps or solve the conjecture.

```js
const X=299903, A=new Uint8Array(X+1), P=[];
for(let p=2;p<=X;p++)if(!A[p]){
 if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const B=new Uint8Array(P.length-1);
for(let n=0;n<B.length;n++){
 let c=(P[n+1]-P[n])/2;
 for(let j=0;j<=n;j++){const a=c;c=Math.abs(c-B[j]);B[j]=a;}
}
const D=1+B.findLastIndex(x=>x>1),k=14,H=64,l=21;
const price=2**Math.floor(Math.log2(l))*(H-2)+(l-1)*(l+2)/2+1;
const cut=new Uint16Array(2**k),u=new Uint8Array(k);
let T=D,paired=0,blind=0;
for(let phase=0;phase<cut.length;phase++){
 for(let j=0;j<k;j++)u[j]=(H-((phase>>j)&1))>>1;
 let m=phase,t=D;
 for(;t<B.length;t++){
  let v=0,p=B[t],hot=0;
  for(let j=0;j<k;j++){
   const e=(m>>j)&1,a=u[j];
   u[j]=Math.max(0,a-((1-e)&p),v-((1-p)&e));hot|=u[j];v=a;p=e;
  }
  m^=(m<<1)|B[t];if(!hot)break;
 }
 cut[phase]=t+1;T=Math.max(T,t+1);
}
for(let phase=0;phase<cut.length;phase++){
 let m=phase,p=0,b=0,t=D;
 for(;t<B.length;t++){
  const x=(m>>(k-1))&1;
  if(t>=cut[phase]&&p<price&&(p+=x)===price)paired=Math.max(paired,t+1);
  if(t>=T&&b<price&&(b+=x)===price)blind=Math.max(blind,t+1);
  if(b===price)break;
  m^=(m<<1)|B[t];
 }
 if(p!==price||b!==price)throw Error('not certified');
}
if([D,T,paired,blind].join()!=='8,248,2800,2851')throw Error('checkpoint');
console.log({D,T,paired,blind});
```
