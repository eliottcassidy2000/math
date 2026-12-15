# Exact mixed-period Gilbreath residue ceilings without enumerating sign words

The previous [exact circular search](https://github.com/eliottcassidy2000/math/blob/02b3a89f49ebda32e597b2949908087a223270c6/research/nemenyi_gilbreath_mixed_periodic_sign_one_third_and_q23_ceilings.md) enumerated necklaces. Keeping the same mixed q-period, strict-sign and flat nonzero residue hypotheses, a finite-state test is polynomial in the prime q (not in its bit length). It matches all known ceilings through 23 and gives these new exact residue ceilings:

| q | Zero-free input residues | Signs | Start phase | Initial (r,v) | Drift C |
|---:|---:|---:|---:|---:|---:|
| 29 | 520 | 518 | 16 | (2,27) | 14 |
| 31 | 585 | 583 | 18 | (1,18) | 9 |
| 37 | 826 | 824 | 0 | (35,36) | 9 |
| 41 | 1010 | 1008 | 24 | (27,23) | 9 |

The [projective turn bound](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md) still supplies the general asymptotic. These finite exact ceilings impose both the residue recurrence and the order of all the turns, and do not assert actual prime realizations.

## Phase automaton and exact feasibility

Scale the common nonzero difference to one. The residue state is (r,v), with r the current residue and v its next increment. A sign transition is (r,v)→(r+v,v±1) in F_q. Over one mixed period the signed sum C is nonzero mod q. The displacement A_j=r_(j+q)−r_j changes by C with each phase step. Rotate the period so that A_0=0. Every candidate then satisfies (r_q,v_q)=(r_0,v_0+C) and

    r_(j+kq) = r_j + k C j.

Conversely, if q sign transitions satisfy that endpoint condition, repeating the recovered sign word gives exactly the stated affine formula on every phase. C≠0 ensures the word is mixed. Time translation by a multiple of q puts the desired window start s in 0,…,q−1 without changing A_0; it only changes allowed initial data. Negation lets us take 1≤C≤(q−1)/2. If r_0=0, an exceptional zero recurs every q positions and cannot maximize these windows: a mixed word with nonzero r_0 has exactly q−1 zeros among q² positions and therefore a zero-free window of at least q terms.

For a proposed nonzero window [s,s+t−1], at phase j forbid each residue −k C j with s≤j+kq<s+t. The q forbidden-residue masks depend on s,t,C but not on an initial pair (r_0,v_0). Run reachability through q layers on q² states, rejecting the forbidden r_j and matching the required endpoint. Enumerate s,C and all initial pairs, and binary search the monotone window length. This is O(q^7 log q) worst-case time and O(q²) working storage; keeping all predecessors for the final witness uses O(q³) storage. The direct recurrence below checks every reported extremizer independently of the affine-mask implementation. A t-vertex nonzero window gives t−2 first-fold signs.

## Archive routes

- [Bounded integer lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) suggest keeping the forbidden integer-window information in the phase masks rather than only counting phase transitions.
- The [Pascal residue switch](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) preserves projected local recurrence data; here the signed word is recovered only after the endpoint test.
- The [cyclic Newton min-plus method](https://github.com/eliottcassidy2000/absolute-shtuka/commit/6ae9690b33d5a2c773bb5ebe08caff73fcc2da74) provides the transfer-matrix analogy. Here layers are position-dependent and the endpoint is a shear-translate, not a closed diagonal entry.

## JavaScript replay

```js
function exact(q){
const Q=q*q, next0=new Uint32Array(Q),next1=new Uint32Array(Q),rr=new Uint16Array(Q);for(let a=0;a<Q;a++){const r=a/q|0,v=a%q,R=(r+v)%q;next0[a]=q*R+(v+q-1)%q;next1[a]=q*R+(v+1)%q;rr[a]=R;}
const mask=new Uint8Array(Q),seen=new Int32Array(Q),bufA=new Int32Array(Q),bufB=new Int32Array(Q),parent=new Int32Array(q*Q);let mark=0;
function feasible(t,trace=false){
for(let s=0;s<q;s++)for(let c=1;c<=q>>1;c++){
 mask.fill(1);
 for(let j=0;j<q;j++){
  const lo=j<s?1:0, hi=Math.floor((s+t-1-j)/q);
  for(let k=lo;k<=hi;k++)mask[j*q+((q-(k*c*j)%q)%q)]=0;
 }
 for(let x=1;x<q;x++)for(let v=0;v<q;v++){
  const start=x*q+v,end=x*q+(v+c)%q;
  let A=bufA,B=bufB,n=1;A[0]=start;
  for(let j=0;j<q-1&&n;j++){
   let m=0,id=++mark,off=(j+1)*q;
   for(let i=0;i<n;i++){
    const a=A[i];if(!mask[off+rr[a]])continue;
    const b=next0[a],d=next1[a];
    if(seen[b]!==id){seen[b]=id;B[m++]=b;if(trace)parent[j*Q+b]=a;}
    if(seen[d]!==id){seen[d]=id;B[m++]=d;if(trace)parent[j*Q+d]=a;}
   }
   const D=A;A=B;B=D;n=m;
  }
  for(let i=0;i<n;i++){let a=A[i];if(next0[a]!==end&&next1[a]!==end)continue;
   if(!trace)return true;
   let w=next1[a]===end?"+":"-";
   for(let j=q-2;j>=0;j--){const b=parent[j*Q+a];w=(next1[b]===a?"+":"-")+w;a=b;}
   let r=x,u=v;for(let j=0;j<s+t;j++){if(j>=s&&!r)throw Error("bad witness");r=(r+u)%q;u=(u+(w[j%q]==="+"?1:q-1))%q;}
   return {q,t,signs:t-2,s,c,x,v,w};
  }
 }
}
return false;
}
let l=q,h=Q;while(h-l>1){let m=(h+l)>>1;if(feasible(m))l=m;else h=m;}
return feasible(l,true);
}
const obs = [3,5,7,11,13,17,19,23,29,31,37,41].map(exact);
if(obs.map(x=>x.signs).join()!=="5,16,33,80,110,185,222,326,518,583,824,1008")throw Error("ceilings");
console.log(obs);
```
