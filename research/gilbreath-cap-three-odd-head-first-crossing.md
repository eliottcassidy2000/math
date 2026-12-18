# Cap three: only threes in a leading odd run can breach a safe wall

Let D be adjacent absolute difference on a finite row with alphabet {0,1,2,3}. A left wall is safe when every first entry through its last nonempty row is 0 or 1. The following exact first-failure test extends the [cap-two first-nonzero certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/85af5143eeb0ac969faeb7dcbcdf0d569fa83c76/abstract-concepts/gilbreath-ternary-first-nonzero-wall-certificate.md).

1. If the first nonzero of the input is 2 or 3 at position j, the first failure is depth j; an all-zero input is safe.
2. Otherwise, at each row with **odd** wall entry, read its maximal leading run of odd entries. If the first 3 in that run is at position r, the wall first fails at depth t+r, where t is the first row depth with such a mark. If no run contains 3, the wall is safe.
3. These marked run windows are exactly the intervals from a 1 in the binary parity wall to just before its next 1, or to the end. The binary parity clock determines the inspection addresses; it cannot determine the marks at them.

## Proof

A nonzero directly after leading zeros moves left unchanged until it reaches the wall. If a row has leading run of odd parities of length R followed by an even, its next parity row starts with R−1 zeros followed by a 1. The 1 reaches the wall after R folds; if the entire row was odd, the remaining parity wall is zero. These windows partition the part of the clock beginning at its first 1.

If the leading odd run consists entirely of ones, the next row starts with R−1 zeros followed by |1−v|=1 for the first even v∈{0,2}; or is entirely zero at the end. All intermediate wall values are safe. But if the first 3 is at position r≥1, the initial r ones followed by 3 give r−1 zeros followed by 2. This 2 marches left unchanged and arrives at depth t+r, inside the same parity window. The r=0 case is immediate. This proof also recovers the alternating-parity slice after one fold as an all-odd head, consistent with the [alternating-parity Zeckendorf certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/0128aeafa24d5032c9ba5d064a26a56f0763f5ae/abstract-concepts/gilbreath-alternating-parity-wall-zeckendorf-bijection.md).

## Where a 3 can come from

Write a=p+2h with binary p,h. Parity evolves independently by XOR. If parents have equal parity, the outgoing high bit is XOR of their high bits. If their parities differ, the outgoing high bit is h_odd AND NOT h_even. Therefore each odd cell has exactly one odd parent, fixed by the parity tape, and a 3 is an initially marked 3 that survived every even-neighbor gate on that path. At each gate an even 2 extinguishes it; a 1 on the path can never turn into a 3. Thus the cap-three obstruction reduces to survival at named head sites, not all high cells in a row. The even gates are indispensable: (1,0,3) and (1,2,3) have identical parity and initial 3 marks but the former fails at depth two and the latter never fails.

## Finite prime replay

Take half-gaps between consecutive odd primes starting at 3. The largest tested prefix here contains 1,048,576 half-gaps through prime 16,290,089. Its first cap-three row is depth 140, with first entry 1. Before its depth-144 cap-two row, there are just two odd heads to inspect, with five odd entries in total; all five are 1. The cap-two row begins 0,1, finishing the tail certificate. The shallow wall through depth 140 still needs its separate check. This only verifies a finite prefix: neither this nor local radix-density control proves that arbitrary prime prefixes reach a safe cap-three strip or exclude survival of a 3 in a marked head.

Exact law and high-bit rule, checked on all 87,380 nonempty rows of lengths ≤8:

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function direct(a){let t=0;for(;a.length;a=D(a),t++)if(a[0]>1)return t;return -1;}
function heads(a){
 const j=a.findIndex(x=>x!==0);
 if(j<0)return -1;if(a[j]>1)return j;
 for(let t=0;a.length;a=D(a),t++)if(a[0]&1){
  for(let i=0;i<a.length&&(a[i]&1);i++)if(a[i]===3)return t+i;
 }
 return -1;
}
let checked=0;for(let n=1;n<=8;n++)for(let w=0;w<4**n;w++){
 const a=Array.from({length:n},(_,i)=>(w>>(2*i))&3);
 if(direct(a)!==heads(a))throw Error(a);checked++;
 let x=a,ori=a.map((u,i)=>(u&1)?i:-1),h=a.map(u=>u>>1),p=a.map(u=>u&1);
 for(;x.length>1;){
  const P=[],H=[],I=[];
  for(let i=0;i+1<x.length;i++){
   P.push(p[i]^p[i+1]);const j=p[i]?i:i+1,k=2*i+1-j;
   H.push(P[i]?h[j]&(1-h[k]):h[i]^h[i+1]);I.push(P[i]?ori[j]:-1);
  }
  x=D(x);if(x.some((u,i)=>u!==P[i]+2*H[i]||u===3&&a[I[i]]!==3))throw Error("lift");
  [p,h,ori]=[P,H,I];
 }
}
console.log(checked);
```

Prime-prefix replay (tuple order: first cap-three depth, cap-two depth, heads checked in between, head entries checked, initial cap-three first-nonzero position and value):

```js
const N=1<<20,L=18000000,C=new Uint8Array(L>>1);
for(let p=3;p*p<L;p+=2)if(!C[p>>1])for(let j=(p*p)>>1;j<C.length;j+=p)C[j]=1;
const g=new Uint8Array(N);let prev=3,n=0;for(let p=5;n<N&&p<L;p+=2)if(!C[p>>1]){g[n++]=(p-prev)/2;prev=p;}
const targets=[128,1024,8192,131072,524288,N];
const a=g.slice(),v=targets.map(()=>[null,null,null,null]);for(let t=0;v.some(z=>z[1]===null);t++){
 let m=0,j=0;
 for(let i=0;i<targets.length;i++){
  if(a[0]>1 && targets[i]>t)throw Error("wall");
  for(;j<targets[i]-t;j++)m=Math.max(m,a[j]);
  const z=v[i];if(m<=3&&z[0]===null){z[0]=t;z[2]=0;z[3]=0;let h=0;while(h<targets[i]-t&&!a[h])h++;z[4]=[h,a[h]??0];if(h<targets[i]-t&&a[h]!==1)throw Error('cap-three start');}
  if(m<=2&&z[1]===null){z[1]=t;let h=0;while(h<targets[i]-t&&!a[h])h++;if(h<targets[i]-t&&a[h]!==1)throw Error('cap-two start');}
  if(z[0]!==null&&z[1]===null&&a[0]%2){
   let u=0;while(u<targets[i]-t&&(a[u]%2)){if(a[u]===3)throw Error("3");u++;}z[2]++;z[3]+=u;
  }
 }
 for(let i=0;i<N-t-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
}
console.log({prev,v});
```

## Archive crosswalk

- [June root-audited gap pigeonhole](https://github.com/eliottcassidy2000/math/blob/601e9c2a4e4d6c608389e913531be261c74da3ad/00-navigation/SESSION-LOG.md): the lengths between marked events partition the clock. Here the maximum alone doesn't determine success; the actual head position of a surviving mark determines first failure.
- [September Collatz strategy-cube parity graph](https://github.com/eliottcassidy2000/math/blob/ee09ce3fa528609e1e98fc3e55d2be3edcb246b0/01-canon/theorems/THM-4474-strategy-cube-provability-by-cycle-densities.md): a parity route is useful only with its transition obligations. Gilbreath's odd parent is unique, but its survival depends on a separate even gate, not on a density of the path.
- [November Chan–Pak first-hit threshold](https://github.com/eliottcassidy2000/math/blob/d82e035ebf5a47e79afb9730a9cc3d7ed4f2e6d2/05-knowledge/results/chanpak_tight_mod_six_20261114/README.md): keep the time and scope of first intersection, not just eventual agreement. Here r is the offset turning the head event at t into the exact first bad time t+r; no tournament realization is asserted.
