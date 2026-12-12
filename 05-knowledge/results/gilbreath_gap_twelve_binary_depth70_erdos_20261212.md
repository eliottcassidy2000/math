# Gilbreath gap-twelve cones are binary by depth 70

**PROVED / FINITE-EXACT.** Every 71-gap window of consecutive primes starting above 17, with all ordinary gaps at most 12, has a binary apex at half-gap depth 70. By applying this to all overlapping windows, every subsequent row is binary inside the capped block. This improves the [depth-99 cutoff](https://github.com/eliottcassidy2000/math/commit/4a29b80addcad26c82400c5f7b8f816874d9fe69), does not require rare gaps of twelve, and is not claimed sharp. Prime cones with larger gaps and the unrestricted Gilbreath conjecture remain open.

## Reduce to an odd last-high row

Use the prior [ternary depth-51 theorem](https://github.com/eliottcassidy2000/math/commit/1e27d261dc06c65ae0c9a745b85a272127c9d023) and the [published two-wing bounds by last-high row](https://github.com/eliottcassidy2000/math/commit/4a29b80addcad26c82400c5f7b8f816874d9fe69). For the apex to be 2, its row immediately after the last row containing a value above 2 must be entirely 0s and 2s. This follows from maximum parentage: a maximum 2 has parents 0 and 2, and an adjacent 0 child equates its parents, propagating the extreme alphabet. Thus the last-high row has constant parity. Values above 2 at depth at least 3 are only 3 and 4.

The branch with no such last-high row at or after depth 3 has row-3 ancestors all in {0,2}; the published unit-and-last-three-gaps path bound is 43, too short here. The even last-high branch has alphabet {0,2,4}, with no jump of magnitude 4 between consecutive entries; its anchored raw-depth bound is 53. Only the odd branch remains. For it the last-high row is in {1,3}, with its **first 3** distinguished. The previous proof used independent left/right length maxima modulo 15015 (through 13), obtaining the loose upper depth 98. Its per-anchor-height maxima already rule out all but 23 last-high depths j when the target is 70.

## Keep the actual terminal parity and every prime modulus

Use the complete 212,668 starting-residue/raw-word anchor bank from that proof. A first 3 at depth j specifies j+1 raw half-gaps, including site positions. Lift each anchor from modulus 1155 to 255255 (through 17). Check all anchor sites. Each left extension adds a raw gap, keeps the new site a unit and requires the new row-j value equal to 1 (otherwise this would not be the first 3). Each right extension tests the unit and allows row-j value 1 or 3. Cache the longest possible extension for each residue, rolling word and direction. Since a cap-six word cannot cross an ordinary unit gap greater than 12 already in the wheel through 11, the extension graph is acyclic. A state with too little remaining length is safely pruned.

For the target d=70 put h=d−j. For each lifted anchor and each feasible split L+R=h, enumerate all exact length-L and length-R extensions. A left-added row-j window needs no right-added gap, and conversely, since the anchor already contains a full j+1 gaps. For the resulting chronological row-j word write its entries as 1+2b_i. The new 2 survives exactly when XOR of b_i over the submasks of h is 1. This is an **exact** output calculation here: the first absolute difference removes the common 1, and all subsequent normalized entries are binary. In the splice the first 3 is at position L, the L earlier marks are zero, and the right marks have their true global position. This avoids confusing independent maximum lengths with a successful Pascal read.

Finally, every surviving raw gap word must omit a partial-sum residue at every prime up to 72 (there are 72 marked points). Primes larger than 72 cannot be exhausted. Those up to 17 are already enforced by the wheel; parity of the prime sites is automatic. For starting primes greater than 101, covering all residues would force an actual marked number equal to zero mod q and greater than q. For starting primes 19 through 101, direct exact enumeration finds no qualifying 71-gap window at all (the longest such start has only 22 gaps of at most 12).

| Last-high depth j | Lifted anchors with enough wing length | Target paths | Rejected by terminal Pascal read | Rejected by extra prime modulus |
|---:|---:|---:|---:|---:|
| 19 | 50 | 101,664 | 47,232 | 54,432 |
| 20 | 94 | 22,080 | 22,080 | 0 |
| 23 | 8 | 172,800 | 172,800 | 0 |
| 24 | 12 | 47,232 | 25,776 | 21,456 |
| 26 | 2 | 384 | 384 | 0 |
| Total | 166 | 344,160 | 268,272 | 75,888 |

All other tested j have no lifted anchor with enough room. These are residue-tagged paths, not distinct raw words. The two rejection columns are separate filters: for j=20,23,26 the larger wheel alone leaves candidates but the Pascal tap cancels all; for j=19,24 the residue checks after the exact terminal tap are necessary for this replay. No claim is made about the best cutoff below 70.

## Three archive draws

- [March metagraph lifts and representative Hamming paths](https://github.com/eliottcassidy2000/math/commit/d6276ea49f57b3760a22e43ed87c369b678f4d8a) suggested preserving the full lifted endpoint instead of treating local maximal directions as one actual path. The residue lift is shared between both wings in the exact join.
- [July prime-grid terminal escape](https://github.com/eliottcassidy2000/math/commit/b9da3d81f4b412e44088282b5d084d7e4d17c9e5) suggested preserving the terminal modular check as distinct from the finite wheel used to normalize the search. Here it removes 75,888 residue-tagged paths.
- [October dyadic parity-break census](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3) suggested retaining exact taps instead of a count of high marks. Even all the surviving wing lengths at j=23 fail when the signed comparison has already reduced to the genuine binary stencil.

## Exact replay

The anchor bank construction and old depth caps are reused from the linked Cauchy replay. The new target routine performs the length-constrained splice and output checks. A separate control bank compares every {1,3} word through length 11 to its literal integer apex and checks the small starting primes.

```js

const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function build(P,F=[0,4]){
 const W=P.reduce((a,b)=>a*b),V=new Uint8Array(W),id=(x,a,b,c)=>x*216+(a-1)*36+(b-1)*6+c-1,G=new Map();for(let x=0;x<W;x++)V[x]=+P.every(p=>x%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=6;a++)if(V[(x+2*a)%W])for(let b=1;b<=6;b++)if(V[(x+2*a+2*b)%W])for(let c=1;c<=6;c++)if(V[(x+2*a+2*b+2*c)%W]){
 const e=[];for(let d=1;d<=6;d++)if(V[(x+2*(a+b+c+d))%W]){const z=D(D(D([a,b,c,d])))[0];if(F.includes(z))e.push([id((x+2*a)%W,b,c,d),+(z!==0),d])}G.set(id(x,a,b,c),e);
 }
 return G;
}


const W=1155,V=Array.from({length:W},(_,x)=>x%3&&x%5&&x%7&&x%11);
const extra=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
function ok(w){const x=[0];for(const g of w)x.push(x.at(-1)+2*g);return !extra.some(p=>p<=x.length&&new Set(x.map(q=>q%p)).size===p)}
function val(a){a=[...a];for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]}
const B=new Map();function rd(w){let z=w.join('');let r=B.get(z);if(r===undefined){r=val(w);if(B.size<500000)B.set(z,r)}return r}
function anchors(){
 const G=build([3,5,7,11]), A=Array.from({length:28},()=>[]);
 function add(j,x,w){if(j<=27&&ok(w))A[j].push({x,w})}
 function wlk(u,n,m,w,x){
   for(const [v,b,c] of G.get(u)){
     const g=[...w,c];if(!ok(g))continue;
     const z=m|(BigInt(b)<<BigInt(n));let f=0n;
     for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
     if(f)add(n+3,x,g);
     if(n+3<27)wlk(v,n+1,z,g,x);
   }
 }
 for(const u of G.keys())wlk(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 return A;
}


function three(A){
 const C=Array.from({length:51},()=>new Map()), direct=build([3,5,7,11],[0,3]);
 function add(j,x,w){C[j].set(x+':'+w.join(''),{x,w})}
 function flat(u,n,m,w,x){for(const [v,b,g] of direct.get(u)){
  const y=[...w,g];if(!ok(y))continue;
  const z=m|(BigInt(b)<<BigInt(n));let f=0n;
  for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
  if(f)add(n+3,x,y);flat(v,n+1,z,y,x)
 }}
 for(const u of direct.keys())flat(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 for(let r=3;r<=27;r++)for(const {x,w} of A[r]){
  function right(w,x,e,bits){
   const n=w.length-1-r;let f=0;
   if(n){for(let i=n;;i=(i-1)&n){f^=bits[i]??0;if(!i)break}if(f)add(w.length-1,x,w)}
   if(w.length>=51)return;
   const core=w.slice(-r);
   for(let g=1;g<=6;g++){
    const y=(e+2*g)%W;if(!V[y])continue;const z=rd([...core,g]);if(z!==1&&z!==4)continue;
    const u=[...w,g];if(ok(u))right(u,x,y,[...bits,+(z===4)]);
   }
  }
  function left(w,x,e,l){
   right(w,x,e,[...Array(l).fill(0),1]);
   if(w.length>=51)return;
   const core=w.slice(0,r);
   for(let g=1;g<=6;g++){
    const y=(x-2*g+W)%W;if(!V[y]||rd([g,...core])!==1)continue;
    const u=[g,...w];if(ok(u))left(u,y,e,l+1);
   }
  }
  left(w,x,(x+2*w.reduce((a,b)=>a+b))%W,0);
 }
 return C.map(m=>[...m.values()]);
}
const expected=[[51,55,34,45,53,63,66,67,75,73,72,70,69,74,61,88,79,74,77,74,75,75,71,70,98,73,68,66,76,77,54,70,75,81,72,63,55,62,49,60,61,63,57,70,49,66,49,63],[40,28,51,48,52,48,53,53,37,53,36,48,48,41,28,31,48,48,32,48,39,39,28,33,34]];

function target(j,B,T,P,limit=6000000){
 const N=P.reduce((a,b)=>a*b,1),VV=new Uint8Array(N);for(let i=0;i<N;i++)VV[i]=+P.every(p=>i%p);
 const right=new Map(),left=new Map(),h=T-j,opts=Array.from({length:h+1},(_,k)=>Number((k&h)===k));
 let visited=0,lifts=0,qual=0,tried=0,badParity=0,badCRT=0,hit=0,example=null;
 function moves(x,core,dir,fn){
  for(let g=1;g<=6;g++){
   const y=(x+2*g*dir+N)%N;if(!VV[y])continue;
   const v=[...core,g],z=rd(v);
   if(z===1||(dir===1&&z===3))fn(g,y,v.slice(1),z);
  }
 }
 function length(x,core,dir){
   const M=dir===1?right:left,k=x+':'+core.join('');if(M.has(k))return M.get(k);
   if(++visited>limit)throw Error('limit at '+j);
   let best=0;moves(x,core,dir,(_g,y,v)=>{best=Math.max(best,1+length(y,v,dir));});
   M.set(k,best);return best;
 }
 for(const {x,w} of B){
  const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
  for(let y=x;y<N;y+=W){
   if(s.some(a=>!VV[(y+a)%N]))continue;lifts++;
   const lx=y,rx=(y+s.at(-1))%N,lc=w.slice(0,j).reverse(),rc=w.slice(-j),lm=length(lx,lc,-1),rm=length(rx,rc,1);
   if(lm+rm<h)continue;qual++;
   for(let L=Math.max(0,h-rm);L<=Math.min(h,lm);L++){
    const LP=[],RP=[],R=h-L;
    function rr(x,core,i,par){
     if(i===R){
      tried++;
      if(par!==1){badParity++;return;}
      const a=[...LP].reverse().concat(w,RP);
      if(!ok(a)){badCRT++;return;}
      if(rd(a)!==2)throw Error("integer apex "+a.join(''));
      hit++;if(!example)example={x:(y-2*LP.reduce((s,d)=>s+d,0)+N)%N,anchor:j,w:a.join('')};return;
     }
     moves(x,core,1,(g,y,v,z)=>{if(length(y,v,1)<R-i-1)return;RP.push(g);rr(y,v,i+1,par^((z===3)?opts[L+i+1]:0));RP.pop();});
    }
    function ll(x,core,i){
     if(i===L){rr(rx,rc,0,opts[L]);return;}
     moves(x,core,-1,(g,y,v)=>{if(length(y,v,-1)<L-i-1)return;LP.push(g);ll(y,v,i+1);LP.pop();});
    }
    ll(lx,lc,0);
   }
  }
 }
 return {T,j,lifts,visited,qual,tried,badParity,badCRT,hit,example};
}

function directControl(){
 let n=0;
 for(let h=1;h<=10;h++)for(let m=0;m<2**(h+1);m++){
  let x=0;const v=Array.from({length:h+1},(_,i)=>1+2*((m>>i)&1));
  for(let i=0;i<=h;i++)if((i&h)===i)x^=(m>>i)&1;
  if(val(v)!==2*x)throw Error("integer Lucas splice");
  n++;
 }
 const p=[];for(let i=2;i<=1500;i++)if(p.every(x=>i%x))p.push(i);
 let longest=0;
 for(let i=0;p[i]<=101;i++)if(p[i]>17){
  let L=0;while(p[i+1+L]-p[i+L]<=12)L++;
  longest=Math.max(longest,L);
 }
 if(longest!==22)throw Error("small starts");
 return n;
}

const A=anchors(),C=three(A),P=[3,5,7,11,13,17],T=70;
if(C.reduce((a,b)=>a+b.length,0)!==212668)throw Error("anchor bank");
let totals=[0,0,0,0],tested=0;
for(let j=3;j<=50;j++)if(expected[0][j-3]>=T){
 const r=target(j,C[j],T,P);
 if(r.hit!==0)throw Error(JSON.stringify(r));
 [r.qual,r.tried,r.badParity,r.badCRT].forEach((x,i)=>totals[i]+=x);
 if(r.tried)console.log(r);
 tested++;
}
if(tested!==23||String(totals)!=="166,344160,268272,75888")throw Error("totals");
console.log({T,tested,totals,controls:directControl()});

```
