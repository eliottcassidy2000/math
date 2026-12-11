# Zero-background Rule 30 readers: unique ancestry and the completed period-16 census

This concerns the moving reader map G(x)=(x OR (x>>1)) XOR (x>>2) of [Euclid's width bounds](https://github.com/eliottcassidy2000/math/commit/6ecb98fd68f09a27b95f6ad62400ca6407b73563), [Rowland's nested side](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf), and [Shannon's exact 250,000-width census](https://github.com/eliottcassidy2000/math/commit/7c288853d4cc8d4cc89f71a85d67378fe1ea0f6b). It is not the return graph of the opposite rim with the OR gate on the two past sites. Here the all-zero *reader background* stays fixed.

**Exact result.** In the zero-background reader map, there are precisely **34,541,082 words returning at time 16**, on **2,159,027 cycles**, at every full width at least **894,235**. No active width 894,236 or higher has a cycle of period dividing 16. The first period-32 birth stays at active width 87,868; the last birth out of the ≤16 bound is at 894,236. Both phase-lap and bit-parallel replays give all 16 birth widths, listed in the code. This is the completed census below a fixed period limit, not a statement that the full late image stops growing.

## Unique ancestry

The new time column c next to a,b satisfies c(t+1)=b(t) XOR (a(t) OR c(t)). Hence from (c,a) one recovers b exactly as
    b(t)=c(t+1) XOR (a(t) OR c(t)).
This works before fixing the absolute time origin and commutes with simultaneous rotations. In particular the phase quotient still has a unique backward edge. Every active phase starts at (1,0) next to the all-zero tail, whose predecessor is (0,0). A nonzero phase in this descendant tree cannot lie on a cycle, since all its predecessors must lead back to zero, and no two distinct paths can merge. This justifies counting the legal lifts as a list without deduplication or a state-set sweep. A fork into two equal-period columns is phase-distinct: a time rotation equating the two children would fix their parent, so its shift is a multiple of the exact parent period.

It also gives a uniform bound at arbitrary period limits. For a dyadic cap D there are
    N_1=4,   N_d=(4^d−4^(d/2))/d  (d=2,4,…,D)
phase orbits of raw column pairs of joint minimal period d. The count follows by removing precisely the pairs periodic already at d/2 and dividing by d. A growing active branch with all periods ≤D cannot visit more than ΣN_d−1 phase orbits, excluding the zero state. This proves that every infinite active branch has unbounded temporal periods. In particular its period at active width j is at least log₄ j + log₄ log₄ j − O(1), by inversion of ΣN_d=O(4^D/D). The number of recurrent words over all periods in width k is consequently at least k(log₄ k+log₄ log₄ k−O(1)), since each active width contributes at least one cycle.

For a fixed full width k, every periodic word with period dividing D is determined by its leftmost two *time* columns of length D via the inverse formula. Thus the entire set returning at time D has at most 4^D words regardless of width. The exact census below improves that uniform bound for D=16. The count stabilizes because all positive active branches leave the bounded-period tree by a finite depth. Distinct rightmost occupied positions are separate copies of the corresponding active width.

## Exact extinction and replay

One reset lap computes c(0) when the adjacent column has a 1. When it is zero, the parity of the farther column decides between a two-way split at equal period and a single doubled orbit. Periods never fall in the growing *word*, since it retains the previous active word as a suffix; minimality of the last pair also follows from the backward reconstruction. Stop a branch when it first doubles above the cap. The intermediate stabilized fixed-point counts for D=1,2,4,8 are 4,14,98,3066. At D=16 the cap tree never has more than six live branches in a layer. The scalar version certifies the bit-parallel affine-prefix recurrence independently.

```js
function widthCap(D,limit=30000000){
 let S=[[1,1,0]],k=1, first=[], last=0,maxBranch=1,count=2,cycles=2;
 for(;k<limit&&S.length;k++){
  let U=[];
  for(const [d,a,b] of S){
   const mask=(1<<d)-1;let c=(a^b)&mask,m=(~a)&mask;
   for(let j=1;j<d;j*=2){c^=m&(c<<j);m&=(m<<j)|((1<<j)-1);}
   let x0=(c>>>(d-1))&1, Z=(c<<1)&mask, Y=Z^(x0?(((m<<1)|1)&mask):0);
   if(a)U.push([d,Y,a]);
   else if(!x0)U.push([d,Z,0],[d,Z^mask,0]);
   else if(d<D)U.push([d*2,Z|((Z^mask)<<d),0]);
   else {last=k; first.push(k+1);}
  }
  S=U;maxBranch=Math.max(maxBranch,S.length);
  count+=S.reduce((q,s)=>q+s[0],0);cycles+=S.length;
 }
 return {D,k,last,maxBranch,count,cycles,first,live:S.length};
}

function slowCap(D,limit=30000000){
 let S=[[1,1,0]],k=1, first=[], last=0,maxBranch=1,count=2,cycles=2;
 for(;k<limit&&S.length;k++){
  let U=[];
  for(const [d,a,b] of S){
   const mask=(1<<d)-1;
   function go(bit){
    let q=0,x=bit;for(let t=0;t<d;t++){q|=x<<t;x=((b>>t)&1)^(((a>>t)&1)|x);}return [x,q];
   }
   const [x0,Z]=go(0),Y=go(x0)[1];
   if(a)U.push([d,Y,a]);
   else if(!x0)U.push([d,Z,0],[d,Z^mask,0]);
   else if(d<D)U.push([d*2,Z|((Z^mask)<<d),0]);
   else {last=k; first.push(k+1);}
  }
  S=U;maxBranch=Math.max(maxBranch,S.length);
  count+=S.reduce((q,s)=>q+s[0],0);cycles+=S.length;
 }
 return {D,k,last,maxBranch,count,cycles,first,live:S.length};
}

const r=widthCap(16),q=slowCap(16);
if(JSON.stringify(r)!==JSON.stringify(q))throw Error("independent implementations differ");
if(r.live || r.last!==894235 || r.count!==34541082 || r.cycles!==2159027 ||
   r.first.join()!=="87868,183185,196190,229339,253538,271597,291258,527725,551911,555814,575212,634887,645656,667053,770533,894236")
  throw Error("period-16 frontier");
console.log(r);

```
