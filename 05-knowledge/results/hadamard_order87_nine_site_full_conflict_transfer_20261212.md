# Exact conflict transfer for unrestricted nine-site order-87 banks

This extends the [128-site exact table](https://github.com/eliottcassidy2000/math/commit/ea399730e184c5259d985aeddb86530bd9017196/05-knowledge/results/gauss_gilbreath_order87_nine_site_transition_94_20261212.md) and the [one-degraded-segment family](https://app.slack.com/archives/C0CR5PHT4LR/p1797077717386269). The optimum for any m>=2 reduces exactly to a radius-eight independent-set problem on a twisted strip. The transfer is not evaluated in closed form here.

Use the collapsed circle of length 32m; segment types repeat mod 16 and route r has residues r and r+8. A full segment F has baseline two and loses one whenever its residue is hit. A live partial segment P has baseline one and loses one exactly when the window hits a vulnerable singleton mark. A dead segment has baseline zero; if one column has no matched pair, read nothing in that segment. Discard unpaired probes throughout. A pair of routes of opposite parities must retain score at least three. A nine-site window sees at most three of their four segment residues, since it can hit both opposite residues of a route only at its endpoints.

## No dead segment improves the 48m bound

A route pair needs baseline at least four, since a burst can always be placed to lower a live baseline score. A pair containing a dead cannot even have baseline four or five. For baseline four the types are either two F and two dead, or one F and two P and one dead. Any two full residues can be hit together, and any vulnerable mark is within eight steps of a hit of the full residue. Both patterns can lose two. For baseline five the types are two F, one P, one dead. Choose a mark on P. If its opposite within its route is F, the windows starting or ending at that mark both hit that F, and together cover all residues, hence some such window also hits the second F. If its opposite is dead, the other route has both F segments. The two residue half-circles hitting that opposite full pair cover every residue; use the placement seeing the chosen mark at its actual column. Thus all three live segments can simultaneously lose one.

Accordingly a route containing a dead must have one F and face only completely full opposite routes. This costs at least 32m on the opposite parity and at least 4m for each route in the first parity, hence at least 48m. The 48m bank itself can be made with all segments active.

## Freeze the active types: all conflicts are pairwise

For a type pattern P/F write f_r for the number of F segments on route r. The conflict graph has a vertex at every address of a P segment in the 32m circle:

1. Antipodal addresses, distance 16m, conflict because they are the two possible singleton marks of one column.
2. Opposite-parity marks at cyclic distance at most eight conflict if one route has f=0. When both routes have f=0 the two hits suffice. Otherwise the mark on the route with f=1 can be hit together with that route's opposite F in either direction, so use the direction that also hits the other mark.
3. Two marks of one route at forward distance eight on a route with f=0 conflict if any opposite route has f=0, or if the actual nine-window between the marks sees the F segment of any opposite route with f=1.

These are sufficient. A route pair of total f>=2 has baseline >=6 and loses at most three. Two routes of f=0 have baseline four, so any bad window hits two marks; these are either opposite-parity marks or same-route endpoints. The remaining type (f=0 opposite f=1) has baseline five. A bad window hits marks on both routes (conflict 2), or hits two marks in the fully partial route and the other route's F (conflict 3). Conversely each conflict except the column rule directly gives a bad window. This is why no triple-contact term is needed at nine.

A virtual P segment receiving no marks is physically upgraded to F. Its score can only improve; virtual feasibility still guarantees a bank. Conversely classify every actual bank by its exact physical types. Thus if W_m is the maximum independence number over the 2^16 type patterns, the exact budget is **64m-2W_m**. One parity entirely P and the other entirely F admits 8m marks, so dead segments are never needed for this formula. Patterns with at most eight P can be ignored when seeking improvements.

## Fixed transfer and asymptotic certificate

Fold into 16m columns carrying digits 0,A,B (no mark, first-half mark, second-half mark). This enforces conflict 1. The other interactions have radius eight in the unfolded circle, only on the same sheet until crossing the seam, where A and B interchange. For each type pattern compile a max-plus transfer T for sixteen columns, keeping the last eight digits. One nonzero digit earns one. On locally legal boundary histories h, with tau exchanging A,B, the exact optimum for that pattern is max_h (T^m)[h,tau(h)]. This can be evaluated with linear dependence on m by a fixed-width scan, or by powering the fixed transfer. The number of pattern types and histories does not grow with m.

In particular the limit of W_m/m equals the largest cycle mean over these fixed transfer graphs. The upper bound follows by peeling cycles, leaving a bounded simple path. For the lower bound repeat a maximizing cycle, joining from and to the all-zero history; each join takes one block, and all-zero blocks pad an arbitrary remainder modulo the cycle length. This gives a finite route to the asymptotic optimum with O(1) error, without assuming the optimal type or the one-degraded-segment family.

## Literal replay

The local graph agrees with direct physical-window scoring on 15,400 active banks through m=8, including 2,642 feasible ones. The separate test rejects 1,193 sub-48m banks with a dead segment.

```js
const mod=(a,n)=>((a%n)+n)%n;
const route=a=>a%8;
function graph(m,P){
 const L=16*m, n=2*L, f=Array.from({length:8},(_,r)=>!P[r]+!P[r+8]);
 const E=Array.from({length:n},()=>[]);
 function add(a,b){if(!E[a].includes(b)){E[a].push(b);E[b].push(a);}}
 for(let a=0;a<n;a++)if(P[a%16]){
  if(a<L)add(a,a+L);
  for(let d=1;d<=8;d++){
   const b=(a+d)%n;if(!P[b%16])continue;
   const r=route(a),s=route(b);
   if((r-s)%2){
    if(f[r]===0||f[s]===0)add(a,b);
   }else if(d===8&&f[r]===0){
    for(let j=1-r%2;j<8;j+=2)
      if(f[j]===0||(f[j]===1&&[j,j+8].some(t=>!P[t]&&mod(t-a,16)<=8))){add(a,b);break;}
   }
  }
 }
 return E;
}
function read(m,A){
 const L=16*m, ring=4*L;
 for(let t=0;t<2*L;t++){
  const sum=Array(8).fill(0),hit=x=>mod(x-t,ring)<9;
  for(let j=0;j<16;j++){
   let least=2;
   for(let c=0;c<m;c++){
    const i=j+16*c, v=A[i];
    const alive1=(v&1)&&!hit(i)&&!hit(i+2*L);
    const alive2=(v&2)&&!hit(i+L)&&!hit(i+3*L);
    least=Math.min(least,+!!alive1 + +!!alive2);
   }
   sum[j%8]+=least;
  }
  if(Math.min(sum[0],sum[2],sum[4],sum[6])+Math.min(sum[1],sum[3],sum[5],sum[7])<3)return false;
 }
 return true;
}
let seed=20261212;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;}
let total=0,ok=0,dead=0;
for(let m=2;m<=8;m++){
 const L=16*m;
 for(let k=0;k<2200;k++){
  const P=Array.from({length:16},()=>rnd()<0.7), p=rnd(), A=Array(L).fill(3);
  for(let a=0;a<L;a++)if(P[a%16]&&rnd()<p)A[a]=rnd()<0.5?1:2;
  const V=A.flatMap((x,a)=>x===1?[a]:x===2?[a+L]:[]),Q=P.map((_,j)=>V.some(x=>x%16===j));
  const E=graph(m,Q), W=new Set(V), predicted=V.every(x=>E[x].every(y=>!W.has(y)));
  if(predicted!==read(m,A))throw Error(['conflict graph',m,k]);
  if(predicted)ok++;
  total++;
  if(k%5===0){
   const t=Math.floor(16*rnd());for(let a=t;a<L;a+=16)A[a]=0;
   const cost=A.reduce((u,x)=>u+2*((x&1)+(x>>1)),0);
   if(cost<48*m){dead++;if(read(m,A))throw Error(['dead',m,cost]);}
  }
 }
}
console.log({total,ok,dead});
```
