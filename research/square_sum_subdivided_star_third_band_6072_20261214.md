# Two repair requests can share one leaf: a 6.072 square-sum bound

The induced subdivided star with (r) arms and center label 2 has height at most **(6.072+o(1))r²**. The [6.253 two-band construction](https://github.com/eliottcassidy2000/math/blob/3a8548f41e8b74bdf58834fec7f4477137e8cf62/research/square_sum_subdivided_star_gap_menu_6253_20261214.md) would bottom out at 6.25 even with perfect acceptance. Here a third band creates a second kind of repair request. If two requests hit the same high port, repair it once.

Use odd indices (t\ge3). The center is 2, port (t) is (t^2-2), and its gap-(q) leaf is (q(2t+q)+2). Use all high indices ((M-4)/3<t\le M). Consider middle indices (M/5\le v\le(M-4)/3) and bottom indices (M/7\le v<M/5). Chosen middle and bottom ports use gap 1 themselves. A stray gap-1 leaf at (t) hits port (v) only if (t=gv+(g^2-1)/2) for odd (g\ge3). For our bands (g\ge7) is impossible. The (g=3) target (3v+4) is high for large (M). The (g=5) target (5v+12) is possible only for the bottom band; skip the (O(1)) bottom indices with (5v+12>M).

Say gap (q) passes at (t) if no prime (5\le p<7q) except (q) divides (2t+q). A middle port survives if its (g=3) target passes one of (3,9,11,17,23,27,29,41,81); assign the first passing gap. A bottom port survives if both its targets pass gap 3 and (5v+12\not\equiv0\pmod3); assign gap 3 to both high targets. Bottom assignments override middle assignments: when their targets coincide, the bottom gap 3 already passes at that high index, and the same repaired leaf has no stray contacts to either requesting port. The test depends on the target, not on who requested it.

Indeed, for a repaired leaf, a square contact to (w) requires (q(2t+q)=g(2w+g)) with (g>0) odd. Since (w\ge M/7) and (t\le M), (g\ge7q) is impossible. Since (t\ge3M/7+4), (g\le q/3) would force (w>3t>M). For a power-of-three gap, (3\nmid 2t+q) (all repaired targets are nonzero mod 3); the guard excludes every prime factor of (g) except 3. Then the valuation forces (g=q). For a prime gap (q\ge11) the target is (1\bmod3) and (q\equiv2\bmod3), so 3 cannot divide the product; the other primes are guarded, and (q^2\ge7q), giving (g=q) again. This means (w=t).

Ports are 3 mod 4 and leaves are 1 mod 4, so no port-port, leaf-leaf or center-leaf sum is a square. Center-port contacts are intended. The smallest repaired leaf exceeds (2M+3), the largest gap-1 leaf. Repaired leaves with different powers of three are separated by valuations; prime-gap leaves have valuation zero at 3, and the larger prime gap excludes the smaller prime in its guard. Within each gap the label strictly increases with its index. All labels are distinct.

The CRT densities among odd indices are (D_1=0.9901045402\ldots) in the middle and (D_2=0.2271412797\ldots) at the bottom. The additional bottom condition cuts out exactly one residue mod 3. The two gap-3 guards there exclude roots of (6v+11) or (10v+27) modulo each odd prime from 5 through 19. This leaves ((1/3+D_1/15+D_2/35)M+O(1)) arms. All leaves have (O(M)) height and ports have at most (M^2-2). One can discard excess entire arms. The coefficient is (6.07171795\ldots).

```js

const Q=[3,9,11,17,23,27,29,41,81];
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2};
const P=[];for(let p=5;p<7*Math.max(...Q);p+=2)if(prime(p))P.push(p);
const G=(q,t)=>P.every(p=>p>=7*q||p===q||(2*t+q)%p!==0);
function bank(M){
 const T=new Map(),low=[];
 for(let v=3;3*v+4<=M;v+=2)if(5*v>=M){
   const t=3*v+4,q=Q.find(q=>G(q,t));if(q){low.push(v);T.set(t,q);}
 }
 for(let v=3;5*v<M;v+=2)if(7*v>=M&&5*v+12<=M){
    const a=3*v+4,b=5*v+12;
    if(b%3&&G(3,a)&&G(3,b)){low.push(v);T.set(a,3);T.set(b,3);}
 }
 const U=[[2,-1]];
 for(const t of [...low,...Array.from({length:(M+1)>>1},(_,i)=>2*i+1).filter(t=>t>=3&&3*t+4>M)]){
   const q=T.get(t)??1,i=U.length;U.push([t*t-2,0],[q*(2*t+q)+2,i]);
 }
 return U;
}
for(const M of [...Array.from({length:180},(_,i)=>i+1),501,1001,2001]){
 const V=bank(M);if(new Set(V.map(([x])=>x)).size!==V.length)throw Error("repeated "+M);
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
   const s=V[i][0]+V[j][0];if(Number.isInteger(Math.sqrt(s))!==(V[i][1]===j))throw Error([M,i,j,V[i],V[j]]);
 }
}
const J=Q.map(q=>new Map(P.filter(p=>p<7*q&&p!==q).map(p=>[p,Array.from({length:p},(_,v)=>v).find(v=>(6*v+8+q)%p===0)])));
let N=0n,D=P.reduce((x,p)=>x*BigInt(p),1n);
for(let m=1;m<(1<<Q.length);m++){let z=1n;for(const p of P){const b=new Set();for(let i=0;i<Q.length;i++)if((m>>i&1)&&J[i].has(p))b.add(J[i].get(p));z*=BigInt(p-b.size)}N+=m.toString(2).replaceAll("0","").length%2?z:-z;}
let B=2n,F=3n;
for(const p of P.filter(p=>p<21)){
 const bad=Array.from({length:p},(_,v)=>v).filter(v=>(6*v+11)%p===0||(10*v+27)%p===0).length;
 B*=BigInt(p-bad);F*=BigInt(p);
}
const denom=105n*D*F,num=35n*D*F+7n*N*F+3n*B*D;
if(1000n*denom**2n>=6072n*num**2n)throw Error("coefficient");
console.log({middle:Number(N)/Number(D),bottom:Number(B)/Number(F),coefficient:(Number(denom)/Number(num))**2,fixture:bank(2001).length});

```

## Two independently chosen passing gaps improve the coefficient to 5.554

For each bottom index, separate the two requests before gluing them. For (a=3v+4), use the gap menu (A=(3,9,11,17,23,27)). For (b=5v+12), choose menu according to (v\bmod3):

| v mod 3 | b mod 3 | Menu at b |
|---|---|---|
|0|0|11,17,23,29|
|1|2|3,9,27,81|
|2|1|3,9,11,17,23,27|

All chosen powers of 3 occur only at a nonzero target mod 3; all chosen prime gaps occur where (2t+q\not\equiv0\bmod3). Therefore the earlier no-stray-contact proof applies verbatim. A shared target keeps any one of the proposed passing gaps. For CRT at (b), do not assume one forbidden root per prime: at prime 5, (10v+24+q) is constant and can forbid all residues. The replay retains the full forbidden residue set, covering this special case.

The exact bottom densities in the three rows are approximately 0.8041727089, 0.8811814197, 0.9391703125. Their average is 0.8748414803, with the middle density unchanged. Consequently the new height bound is **(5.554+o(1))r²**, since the coefficient is about 5.5536781434. These are fixed finite CRT menus, and the (O(1)) count error is uniform in (M).

The first replay is the construction with the new bottom menus. The second computes their joint density by inclusion-exclusion independently at both targets.

```js

const Q=[3,9,11,17,23,27,29,41,81];
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2};
const P=[];for(let p=5;p<7*Math.max(...Q);p+=2)if(prime(p))P.push(p);
const G=(q,t)=>P.every(p=>p>=7*q||p===q||(2*t+q)%p!==0);
function bank(M){
 const T=new Map(),low=[];
 const QA=[3,9,11,17,23,27], QB=[[11,17,23,29],[3,9,27,81],[3,9,11,17,23,27]];
 for(let v=3;3*v+4<=M;v+=2)if(5*v>=M){
   const t=3*v+4,q=Q.find(q=>G(q,t));if(q){low.push(v);T.set(t,q);}
 }
 for(let v=3;5*v<M;v+=2)if(7*v>=M&&5*v+12<=M){
    const a=3*v+4,b=5*v+12;
    const x=QA.find(q=>G(q,a)),y=QB[v%3].find(q=>G(q,b));
    if(x&&y){low.push(v);T.set(a,x);T.set(b,y);}
 }
 const U=[[2,-1]];
 for(const t of [...low,...Array.from({length:(M+1)>>1},(_,i)=>2*i+1).filter(t=>t>=3&&3*t+4>M)]){
   const q=T.get(t)??1,i=U.length;U.push([t*t-2,0],[q*(2*t+q)+2,i]);
 }
 return U;
}
for(const M of [...Array.from({length:180},(_,i)=>i+1),501,1001,2001]){
 const V=bank(M);if(new Set(V.map(([x])=>x)).size!==V.length)throw Error("repeated "+M);
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++){
   const s=V[i][0]+V[j][0];if(Number.isInteger(Math.sqrt(s))!==(V[i][1]===j))throw Error([M,i,j,V[i],V[j]]);
 }
}

```

```js

const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2};
function both(QA,QB){
 const P=[];for(let p=5;p<7*Math.max(...QA,...QB);p+=2)if(prime(p))P.push(p);
 const FA=QA.map(q=>P.map(p=>p<7*q&&p!==q?Array.from({length:p},(_,v)=>v).filter(v=>(6*v+8+q)%p===0):[]));
 const FB=QB.map(q=>P.map(p=>p<7*q&&p!==q?Array.from({length:p},(_,v)=>v).filter(v=>(10*v+24+q)%p===0):[]));
 function mix(F){
  let U=[];for(let m=1;m<(1<<F.length);m++){
   let i=0,A=[];for(let j=0;j<F.length;j++)if((m>>j)&1){i++;A.push(F[j]);}
   U.push([i%2?1n:-1n,P.map((_,z)=>[...new Set(A.flatMap(g=>g[z]))])]);
  }return U;
 }
 let z=0n,D=P.reduce((a,p)=>a*BigInt(p),1n);
 for(const [s,A] of mix(FA))for(const [t,B] of mix(FB)){
  let a=1n;for(let i=0;i<P.length;i++)a*=BigInt(P[i]-new Set([...A[i],...B[i]]).size);z+=s*t*a;
 }
 return [z,D];
}
const QA=[3,9,11,17,23,27], QB=[[11,17,23,29],[3,9,27,81],[3,9,11,17,23,27]];
const r=QB.map(B=>both(QA,B));
let S=[0n,1n];for(const [n,d] of r)S=[S[0]*d+n*S[1],S[1]*d];
S[1]*=3n;
if(S[0]*1000000000n<=874841480n*S[1])throw Error('bottom density');
const rate=35000000000n+7n*990104540n+3n*874841480n;
if(1000n*105000000000n**2n>=5554n*rate**2n)throw Error('coefficient');
console.log({r:r.map(([a,b])=>Number(a)/Number(b)),total:Number(S[0]*1000000000000n/S[1])/1e12,coefficient:1/(1/3+0.9901045402988676/15+(Number(S[0]*1000000000000n/S[1])/1e12)/35)**2});

```
