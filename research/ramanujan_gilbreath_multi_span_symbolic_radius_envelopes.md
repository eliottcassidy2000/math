# Invert the Gilbreath wheel across disjoint fixed spans

The [single-span symbolic inverse](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md) extends to any number of disjoint fixed landmark spans, with one shared wheel omission and one global marked-row target. The useful operation is to **sum local upper envelopes**, not to take the Cartesian product of their witness states. This extends the fixed-radius separation in the [four-bound atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md).

Fix the omitted residue at every wheel prime once for the entire tape. Include every landmark in the phase checks, and take every span to have fixed endpoints, so its total perturbation is zero. If spans are separated by unmodified sites, check those sites separately. At top radii k=Wq+W−1, split q into integer sectors at all physical lower saturations. In a sector start the Pareto DP for each span at its first q=q₀. Let x=q−q₀. A compatible state has plus interval [L,U] and minus interval [M,V] at x=0. Let p and n be the group sizes and let p₀,n₀ count their unsaturated lower endpoints. Its new intervals are
`[L−Wp₀x,U+Wpx]` and `[M−Wn₀x,V+Wnx]`.

The state is live exactly when L+M≤W(p₀+n₀)x and −(U+V)≤W(p+n)x. Indeed the intersection of the plus interval with the negative minus interval already has both individual widths nonnegative and all endpoints on the same W-rail. Those are its two remaining lower-versus-upper tests. Take the maximum of zero and the two ceiling cutoffs; a positive numerator over zero gives infinity. For a live state the exact best plus total is
`min(U+Wpx,−M+Wn₀x)`.
Both slopes depend only on the span and sector. The plus total suffices because the marked signed sum is twice it under zero total change.

For each state record its activation and the at-most-one integer switch of its active upper line. Sweep these events, keeping the largest intercept for each of the two slopes (two max-heaps with deletion). In an interval between events, the span's upper envelope is the maximum of at most two lines, so it has at most one extra switch there. A span with S terminal states therefore produces O(S) affine pieces in O(S log(S+1)) arithmetic operations. If either group is empty, coincident slopes just share a heap. A span with no live state is marked infeasible. Merge the pieces of all spans, sum slopes and intercepts, and test the global target on each common piece by one affine inequality. Every maximizing point has separate span witnesses, which concatenate since the landmarks and the omitted residues agree; this proves exactness. Minimize across the CRT omission choices, then refine inside the winning radius block with the ordinary fixed-radius test. For span budget H (sum of all original half-gaps) nothing can improve after radius H, since each new positive half-gap is bounded by its own total span. The arithmetic-operation count is polynomial in driver count and numerical W, with no search in the magnitude of H. Bit complexity still depends on H.

The construction permits a single global marked comparison across disjoint spans. It does not give this separation for interleaved constraints or distinct simultaneous marked comparisons, nor does it give actual consecutive-prime realizations. A natural next test is to add on each span a forced two-level alternating template such as the [97–113 six-prime packet](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md): if its two-level constraint couples spans, independent local witnesses need no longer glue.

## Replay

The event replay below uses direct scans in place of heaps, and compares with exact positive compositions on 2,000 fixed-span instances with two or three spans, including 540 finite inverses. The wheel in the replay is prime with one fixed omitted residue; the proof uses the same single composite phase and tests it separately at every wheel prime.

```js

const mod=(x,m)=>(x%m+m)%m, sum=x=>x.reduce((a,b)=>a+b,0);
function records(d,s,W,miss,h,q){
 let A=[[0,0,0,0]],k=W*q+W-1;
 if(mod(h,W)===miss)return [];
 for(let j=0;j<d.length;j++){
  h+=2*d[j];let nxt=new Map,lo=Math.max(-k,1-d[j]),i=s[j]>0?0:2;
  for(const x of A)for(let r=0;r<W;r++){
   let y=x.slice(),l=lo+mod(r-lo,W),u=k-mod(k-r,W);
   y[i]+=l;y[i+1]+=u;
   if(l>u||mod(h+2*(y[0]+y[2]),W)===miss)continue;
   let key=y.join();nxt.set(key,y);
  }
  A=[...nxt.values()];
 }
 const p=s.filter(x=>x>0).length,pu=d.filter((x,i)=>s[i]>0&&x-1>k).length,nu=d.filter((x,i)=>s[i]<0&&x-1>k).length;
 return A.filter(([l,u,m,v])=>mod(l+m,W)===0).map(([l,u,m,v])=>{
  const jump=(x,y)=>x<=0?0:y?Math.ceil(x/y):Infinity;
  return [Math.max(jump(l+m,W*(pu+nu)),jump(-v-u,W*d.length)),u,W*p,-m,W*nu];
 });
}
function inverse(ds,ss,W,miss,T){
 const H=sum(ds.flat()),Q=Math.ceil(H/W)+1;
 const cuts=[...new Set([0,Q,...ds.flat().map(x=>Math.max(0,Math.ceil((x-W)/W))).filter(x=>x<Q)])].sort((a,b)=>a-b);
 for(let i=0;i+1<cuts.length;i++){
  const q=cuts[i],D=cuts[i+1]-q;
  let h=0,B=ds.map((d,j)=>{let a=records(d,ss[j],W,miss,h,q);h+=2*sum(d);return a;});
  let X=new Set([0,D]);
  // Reference event replay (scan records instead of maintaining heaps).
  for(const A of B)for(const [e,c,a,d,b] of A)if(e<D){
   X.add(e);if(a!==b){const t=Math.floor((d-c)/(a-b))+1;if(t>e&&t<D)X.add(t);}
  }
  let E=[...X].sort((a,b)=>a-b);
  for(let j=0;j+1<E.length;j++){
   let l=E[j],r=E[j+1]-1,lines=[];
   for(const A of B){
    let M=new Map;
    for(const [e,c,a,d,b] of A)if(e<=l){
     let use=c+a*l<d+b*l||(c+a*l===d+b*l&&c+a*r<=d+b*r);
     let slope=use?a:b,offset=use?c:d;
     M.set(slope,Math.max(M.get(slope)??-Infinity,offset));
    }
    if(!M.size)break;lines.push([...M]);
   }
   if(lines.length!==B.length)continue;
   const C=new Set([l,r+1]);
   for(const A of lines)if(A.length===2){const [[a,c],[b,d]]=A,t=Math.floor((d-c)/(a-b))+1;if(t>l&&t<=r)C.add(t);}
   const F=[...C].sort((a,b)=>a-b);
   for(let k=0;k+1<F.length;k++){
    let m=F[k],n=F[k+1]-1;const f=x=>sum(lines.map(A=>Math.max(...A.map(([a,c])=>a*x+c))));
    let V=f(m);if(V>=T)return q+m;if(n===m||f(n)<T)continue;
    return q+m+Math.ceil((T-V)/(f(m+1)-V));
   }
  }
 }
 return Infinity;
}
function brute(ds,ss,W,miss,T){
 let h=0;const B=ds.map((d,j)=>{
  let z=[],base=h,H=sum(d);h+=2*H;
  function rec(i,remaining,c,k){
   if(mod(base+2*(H-remaining),W)===miss)return;
   if(i===d.length){if(!remaining)z.push([c,k]);return;}
   for(let a=1;a<=remaining-(d.length-i-1);a++)rec(i+1,remaining-a,c+(ss[j][i]>0?a-d[i]:0),Math.max(k,Math.abs(a-d[i])));
  }
  rec(0,H,0,0);return z;
 });
 let best=Infinity;
 function go(j,c,k){if(j===B.length){if(c>=T)best=Math.min(best,Math.floor(k/W));return;}for(const [a,b] of B[j])go(j+1,c+a,Math.max(k,b));}
 go(0,0,0);return best;
}
let seed=8239;const rand=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%m;
let n=0,finite=0;
for(;n<2000;n++){
 const ds=Array.from({length:2+rand(2)},()=>Array.from({length:2+rand(2)},()=>1+rand(5)));
 const ss=ds.map(d=>d.map(()=>rand(2)?1:-1)),W=[3,5,7][rand(3)],miss=rand(W),T=rand(10)-2;
 const a=inverse(ds,ss,W,miss,T),b=brute(ds,ss,W,miss,T);if(a!==b)throw Error(JSON.stringify({ds,ss,W,miss,T,a,b}));if(a<Infinity)finite++;
}
console.log({n,finite});
```
