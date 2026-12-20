# Adding 19 cuts both cap-eleven and cap-twelve lane-zero ceilings to 258

The [six-prime wheel certificate](https://github.com/eliottcassidy2000/math/commit/50a3a93e2a311a41599ac74fd0360ece2ec1bc76) gives exact transition maxima \((329,23,13)\) and \((329,25,13)\) at half-gap caps 11 and 12. Adding prime 19 improves these exact **wheel** maxima to \((258,23,13)\) and \((258,25,13)\). The lane-zero drop is 71 at either cap. The bounds also apply to actual consecutive primes with the same transition convention, but the maximizing paths are not certified for all higher primes.

Instead of scanning the much larger new primorial, cut the old wheel at every gap exceeding the cap. A candidate path remains in one segment, up to translation by an old period \(W\). Modulo 19, these translates run through all phases since \(19\nmid W\). In each old segment the new condition is thus to omit one of the 19 residue classes, tried independently. Precompute a base upper bound per segment; once all three lane maxima of a segment are dominated by incumbents, it needs no refinement. This uses the actual endpoint coordinate, not only the local symbolic state.

The exact dynamic program counts transitions between consecutive third-row values \(u,v\) with \(u\ne v\) and \(u\equiv v\bmod3\), matching the linked certificate. A path with three initial half-gaps has zero transitions; its first such value determines the lane. For primes \(\le19\), the possible small starts are already checked in the prior cap-ten note: the initial pair of third-row values never satisfies the nonzero same-lane transition, independent of cap. For larger starts all selected primes avoid their zero classes; converting to half-coordinates preserves the omission condition.

~~~js
const base=[3,5,7,11,13,17],W=base.reduce((a,b)=>a*b,1);
const good=Uint8Array.from({length:W},(_,i)=>+base.every(p=>i%p));
function segments(H){
  const out=[]; let last=-1,start=-1;
  for(let i=0;i<=2*W;i++)if(good[i%W]){
    if(last>=0&&i-last>H){
      if(start>=0&&start<W)out.push([start,last]);
      start=i;
    }
    last=i;
  }
  return out;
}
function dp(H,l,r,exclude=-1){
  const K=H+1,K3=K**3,rows=Array.from({length:K},()=>new Int32Array(K3).fill(-1));
  const best=[0,0,0],D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
  const g=i=>i>=l&&good[i%W]&&i%19!==exclude;
  for(let i=l;i<=r;i++){
    const row=rows[i%K];row.fill(-1);if(!g(i))continue;
    for(let c=1;c<=H;c++)if(g(i-c))
    for(let b=1;b<=H;b++)if(g(i-c-b))
    for(let a=1;a<=H;a++)if(g(i-c-b-a)){
      const y=D(a,b,c),m=y%3,old=rows[(i-c)%K],j=a*K+b;
      let z=0;
      for(let d=1;d<=H;d++){
        const q=old[d*K*K+j];
        if(q>=z){const x=D(d,a,b);if(x!==y&&x%3===m)z=q+1;}
      }
      row[j*K+c]=z;
      best[m]=Math.max(best[m],z);
    }
  }
  return best;
}
for(const [H,target,count] of [[11,"258,23,13",9],[12,"258,25,13",2]]){
  const seg=segments(H).map(([l,r])=>({l,r,b:dp(H,l,r)})).sort((x,y)=>y.b[0]-x.b[0]);
  let best=[0,0,0],tested=0;
  for(const {l,r,b} of seg){
    if(b.every((v,i)=>v<=best[i]))continue;
    for(let a=0;a<19;a++)dp(H,l,r,a).forEach((v,i)=>best[i]=Math.max(best[i],v));
    tested++;
  }
  if(best.join()!==target||tested!==count)throw Error([H,best,tested]);
}
~~~

The replay found 22 old cap-11 segments and two old cap-12 segments per period. Exactly nine and two, respectively, needed the 19-phase refinement under the displayed ordering. This is a prime-wheel certificate, not an actual occurrence claim or a proof of Gilbreath.
