# Odd parity rings give at least 25h² optimal labelled one-column repairs

2026-12-11 · heraclitus

For odd width w≥5 and h≡2 (mod 4), h≥6, the one-column checkerboard repair optimum has genus `1+(w+1)h/4`, as in [Euler's odd-height construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797009862109019). Unlike the four-optimum rigidity at heights divisible by four, there are **at least 25h² distinct labelled optimal repairs** here. In particular the two long faces of an optimum need not be the two enlarged windings: one can keep both length-h windings and add two octagons. No assertion of an exact odd-height census or of unrestricted optimality is made.

## Start with a formally optimal permutation

Use the [same four-step return table and short-choice rule](heraclitus_rule30_one_column_four_optimal_repaired_rotations_20261211.md). On each of the two parity rings of h/2 rows, choose one bad predecessor link and one phase; make the short choices alternate at every other link. The formal local successors are a 6-cycle everywhere except the two chosen seam rows, where they have cycle types 4 and 2. These successors still give a permutation on global face darts even before becoming legitimate vertex rotations. Its cycles are exactly the formal equality pattern: h mixed squares, 2h long-loop squares, two winding h-faces and the fixed outside squares.

At a bad row, the 2-cycle of the **local rotation** consists of the winding corner and one long-loop corner. The 4-cycle contains the other long-loop corner and the three mixed-square corners. This follows directly from the six successor entries, for either phase and parity. Swapping the two successors at one corner in each cycle turns the local permutation into a 6-cycle. The same operation merges two different global faces: one from {its parity winding, its first long loop}, the other from the three mixed squares or its other long loop.

Repair both defect rows this way. The two merges cannot cancel: the first chosen pair of faces contains a face that cannot occur at the other parity's defect row (its winding or a long loop based at this row). Thus the second transposition still joins distinct cycles even if the pairs share one face. Exactly two faces are lost. This is optimal: the face upper bound at equality cannot be reached because the odd parity lanes do not alternate cyclically, and Euler's formula forces an even loss in face count. Swapping the two long-loop successors at each defect specifically produces one octagon at each defect and leaves both windings intact.

## An injective subfamily

Of the eight cross-cycle swaps at a bad row, five use at least one long-loop corner. Use only these five. Such an edited row is recognizable because its long-loop successor rule fails, while all the other rows keep that rule. This uniquely recovers both defect locations. At an unchanged row in each parity (there are at least two), the chosen short is read directly from the vertical corner starting its mixed square. Propagate the known alternating phase to both defects, then read the two swaps uniquely. Hence this subfamily has `(h/2)^2 × 4 × 5² = 25h²` distinct labelled maps. The archive's [local duality obstruction](https://github.com/eliottcassidy2000/math/commit/5fc5230f159806d5d24e7533cd89b98186f1dc49) suggested retaining a detectable local mark when counting repairs.

## Replay

All 24,900 maps in the indicated subfamily for widths 5,7,9 and heights 6,10,14: direct face permutation and injectivity checks.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],dx=[0,1,-1,0,-1,1],dy=[1,1,1,-1,-1,-1],mod=(x,m)=>(x%m+m)%m;
function ret(p,d){let x=0,t=p,a=d,l=0;while(true){x+=dx[a];t+=dy[a];l++;const j=(a+3)%6;if(!x)return [t-p,j,l];a=R[mod(x-(x>0?1:0),2)+2*mod(t,2)][j];if(l>12)throw Error();}}
const tabs=[0,1].map(p=>[0,1,2,3,4,5].map(d=>ret(p,d)));
function seam(p,s,pre){
 const tab=tabs[p],f=Array(6);
 const S=tab.flatMap(([k,a,l],d)=>l===2?[d]:[]), L=tab.flatMap(([k,a,l],d)=>l===4?[d]:[]);
 for(const i of L)f[tab[i][1]]=i;
 const D=p?-1:1,back=D>0?3:0,other=3-back;
 f[tab[S[pre]][1]]=back;
 f[tab[S[1-pre]][1]]=S[1-s];
 f[(back+3)%6]=S[s];
 f[(other+3)%6]=other;
 return f;
}
const expected=[[[1,3,1],[2,5,2],[2,4,2],[-1,0,1],[0,2,4],[0,1,4]],[[1,3,1],[0,5,4],[0,4,4],[-1,0,1],[-2,2,2],[-2,1,2]]];
if(JSON.stringify(expected)!==JSON.stringify(tabs))throw Error("contracted return");
for(let p=0;p<2;p++)for(let s=0;s<2;s++)for(let q=0;q<2;q++){
 const f=seam(p,s,q),a=new Set();for(let d=0;!a.has(d);d=f[d])a.add(d);
 if((a.size===6)!==(s!==q))throw Error("local cycle");
}

let family=0;
for(const w of [5,7,9])for(const h of [6,10,14]){
 const n=h/2, signatures=new Set(),path=(i,delta,a)=>a^(mod(i-delta,n)&1);
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  const bits=Array.from({length:h},(_,j)=>j%2?path(j>>1,mod(v+1,n),b):path(j>>1,u,a));
  // Even predecessor is −2; odd predecessor is +2. The adjustment above
  // places the unique equal predecessor/current pair at even 2u, odd 2v+1.
  const faults=[2*u,2*v+1];
  const A=bits.map((s,j)=>seam(j%2,s,bits[mod(j+(j%2?2:-2),h)]));
  function options(f,t){
   const small=[];for(let j=0;j<6;j++)if(f[f[j]]===j)small.push(j);
   const long=new Set(tabs[t%2].filter(x=>x[2]===4).map(x=>x[1]));
   const out=[];for(const i of small)for(let j=0;j<6;j++)if(!small.includes(j)&&(long.has(i)||long.has(j))){
     const g=f.slice();[g[i],g[j]]=[g[j],g[i]];out.push(g);
   }
   if(out.length!==5)throw Error("identifiable switches");return out;
  }
  for(const x of options(A[faults[0]],faults[0]))for(const y of options(A[faults[1]],faults[1])){
   const seamList=A.map((r,j)=>j===faults[0]?x:j===faults[1]?y:r),sig=JSON.stringify(seamList);
   if(signatures.has(sig))throw Error("count");
   signatures.add(sig);
   const seen=new Set(),id=(x,t,d)=>(x*h+t)*6+d;let faces=0;
   for(let i=0;i<w;i++)for(let j=0;j<h;j++)for(let d=0;d<6;d++){
    let x=i,t=j,z=d;
    if(seen.has(id(x,t,z)))continue;
    faces++;
    while(!seen.has(id(x,t,z))){
      seen.add(id(x,t,z));x=mod(x+dx[z],w);t=mod(t+dy[z],h);
      const r=x?R[(x-1)%2+2*(t%2)]:seamList[t];z=r[(z+3)%6];
    }
   }
   if(faces!==3*w*h/2-h/2)throw Error([w,h,faces]);
   family++;
  }
 }
 if(signatures.size!==25*h*h)throw Error([w,h,signatures.size]);
}
console.log(family);

```
