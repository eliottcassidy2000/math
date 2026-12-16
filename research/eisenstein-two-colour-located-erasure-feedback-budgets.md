# Located erasures separate observed from certified Eisenstein colors

Use the two opposite phase events S (scalar shortcut) and B (matrix height more than three times scalar height) of [the joint phase law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8ab52868950cbab080e777719c455e548ce8cc66/sources/eisenstein-joint-shell-basis-antipodal-word-complexity.md). We test the starting depth and then raise exactly one of the two named precisions, at 7 or 349, by one at each step. No jumps or revisits. A located erasure still consumes the test and its depth. Live replies are correct. This extends [the clean six-test both-color schedule](https://github.com/eliottcassidy2000/absolute-shtuka/blob/93f8753d2c083fb7a42d7cf9745ac5aa1786f765/sources/marked-eisenstein-both-height-colours-six-probe-clock.md) and distinguishes it from [certifying one potentially erased scalar win](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9acd2f8265c226e538f487791c4db49eef0d3f59/research/fermat-eisenstein-monotone-winning-depth-lies-erasures.md).

Exact worst-case budgets:

| Located erasures | See either: adaptive / fixed | See both: adaptive / fixed | Name a tested depth for each color, inference allowed: adaptive |
|---:|---:|---:|---:|
| 0 | 3 / 3 | 6 / 6 | 6 |
| 1 | 6 / 6 | 9 / 12 | 6 |
| 2 | 7 / 8 | 10 / 15 | 8 |
| 3 | 9 / 10 | not computed | 9 |
| 4 | 10 / 11 | not computed | not computed |

Thus when reports must actually show both colors, the first erased bit creates a three-test feedback advantage and the second creates a five-test advantage. If inferred depths may be named, a single erasure costs nothing: any clean six-test both-color cover remains a certificate, because if exactly one color was not observed it had to be at the sole erased test. Two missing colors cannot be hidden in one erased test. For two erasures the adaptive certificate needs eight, not ten. This promises the color or a certified tested depth, not a better affine height solution.

A shortest fixed schedule for seeing both with one erasure is the initial test then **7,7,7,7,7,349,7,7,7,7,7**. With two erasures there are just two shortest fixed schedules, one of which is **349,349,349,7,349,349,349,349,349,349,7,349,349,349** after the start. These schedules in each case produce the required repeated coverage of each color, so no placement of the erasures can hide either one.

## Exact computation on endpoints and open chambers

For depth horizon D generate the shifts indexed by a+b<D. The exact phase endpoints use Eisenstein integer representatives: the increments are 2−ω and 20+3ω, the width is arg(4+ω), and the antipodal displacement in the phase circle of circumference π/3 is arg(2+ω). Sorting uses the cross product after rotation into a sixty-degree unit sector. Include not just each open interval between successive endpoints, but each endpoint as its own atom. A strict arc does not cover its two endpoints. For the either-color task, double phase and use the two squared increments and the squared-width representative, inheriting the same endpoint convention.

A state stores its current depths, remaining erasure stock, the bitset of compatible atoms, and the colors already observed. A non-erased answer intersects the compatible set with the appropriate arc or neutral region; an erased answer does not change that set. After each possible answer choose one of the two depth advances. Terminate when the live-reply condition is met. For the certificate version also remember erased depths: a missing color is certified if every compatible atom lies inside its color arc at **one particular** erased depth. Note that knowing some erased depth had each color without being able to name which does not count. These are necessary and sufficient conditions for termination since live data fixes precisely the stated phase atoms.

In a fixed schedule each required color needs multiplicity e+1 at every atom, otherwise the adversary erases all hits of that color. This criterion also gives the upper policy and the exact count of shortest fixed schedules by binary path enumeration. For the adaptive cases, the recursion examines all possible answers and permits either depth advance, so failing the preceding horizon proves a lower bound, including for arbitrary online feedback strategies. Admitting all phases is the unknown-phase model; the arithmetic rails are dense and the code also includes boundary phases rather than relying on density at a boundary.

## Replay

```js
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d]
const inv=([a,b])=>[a-b,-b],turn=[1n,1n],one=[1n,0n]
function red(z){for(let i=0;i<6;i++,z=mul(z,turn))if(z[0]>z[1]&&z[1]>=0n)return z;throw Error("zero")}
const rs=(a,b)=>red(mul(a,b)),sq=x=>rs(x,x)
const cmp=(a,b)=>{const d=a[1]*b[0]-a[0]*b[1];return d<0n?-1:d>0n?1:0}
const z=sq([2n,-1n]),w=sq([20n,3n]),length=sq([4n,1n])
function powers(a,n){let r=one,V=[];for(let i=0;i<n;i++,r=rs(r,a))V.push(r);return V}
function covers(G){
 G=G.sort(cmp).filter((x,i,V)=>!i||cmp(V[i-1],x))
 return G.length>1&&G.every((x,i)=>cmp(rs(G[(i+1)%G.length],inv(x)),length)<0)
}

const either=(()=>{
function calc(D,e){
 const P=powers(z,D),Q=powers(w,D),seams=[], G=[];
 for(let a=0;a<D;a++){G[a]=[];for(let b=0;b<D-a;b++){
   const lo=rs(P[a],Q[b]),hi=rs(lo,length);
   G[a][b]={lo,hi};seams.push(lo,hi);
 }}
 seams.sort(cmp);const U=seams.filter((x,i)=>!i||cmp(seams[i-1],x));let N=2*U.length,full=(1n<<BigInt(N))-1n;
 const index=z=>U.findIndex(u=>!cmp(u,z));
 for(let line of G)for(let t of line){let a=2*index(t.lo),b=2*index(t.hi),m=0n;
   for(let i=(a+1)%N;i!==b;i=(i+1)%N)m|=1n<<BigInt(i);t.hit=m;}
 const memo=new Map();
 function go(a,b,r,S){if(!S)return true;if(a+b>=D)return false;
   const key=[a,b,r,S].join();if(memo.has(key))return memo.get(key);
   const tail=(k,R)=>!R||a+b+1<D&&(go(a+1,b,k,R)||go(a,b+1,k,R));
   const ans=tail(r,S&(full^G[a][b].hit))&&(!r||tail(r-1,S));memo.set(key,ans);return ans;}
 function fixed(a,b,list,rope){
   if(list.length===D){
     let m=Array(e+2).fill(0n);m[0]=full;
     for(let h of list)for(let k=e+1;k>0;k--)m[k]|=m[k-1]&h;
     return m[e+1]===full?[rope]:[];
   }
   return [...fixed(a+1,b,[...list,G[a+1][b].hit],rope+"7"),
           ...fixed(a,b+1,[...list,G[a][b+1].hit],rope+"Q")];
 }
 return {D,e,ad:go(0,0,e,full),fixed:fixed(0,0,[G[0][0].hit],""),states:memo.size};
}
const rows=[];for(let e=0;e<=4;e++){
 let firstA=null;for(let D=1;D<=16;D++){
   const r=calc(D,e);if(r.ad&&!firstA)firstA=D;
   if(r.fixed.length){rows.push({e,ad:firstA,D:r.D,number:r.fixed.length,w:r.fixed[0],states:r.states});break;}
 }}return rows;
})();
const bothLive=(()=>{
function both(D,e){
 const Z=red([2n,-1n]),W=red([20n,3n]),width=red([4n,1n]),phase=red([2n,1n]);
 const U=powers(Z,D),V=powers(W,D),seams=[],G=[];
 for(let a=0;a<D;a++){G[a]=[];for(let b=0;b<D-a;b++){
  const lo=rs(U[a],V[b]),hi=rs(lo,width),l2=rs(lo,phase),h2=rs(hi,phase);G[a][b]={lo,hi,l2,h2};seams.push(lo,hi,l2,h2);
 }}
 seams.sort(cmp);const ss=seams.filter((x,i)=>!i||cmp(seams[i-1],x));const N=2*ss.length,full=(1n<<BigInt(N))-1n;
 const ix=z=>ss.findIndex(x=>!cmp(x,z));
 function interval(lo,hi){let a=2*ix(lo),b=2*ix(hi),m=0n;for(let i=(a+1)%N;i!==b;i=(i+1)%N)m|=1n<<BigInt(i);return m;}
 for(const G0 of G)for(const t of G0){t.C=[interval(t.lo,t.hi),interval(t.l2,t.h2)];t.C.unshift(full^(t.C[0]|t.C[1]));}
 const cache=new Map();
 function go(a,b,r,S,k){if(!S||k===3)return true;if(a+b>=D)return false;const K=[a,b,r,S,k].join();if(cache.has(K))return cache.get(K);
   const tail=(rr,SS,kk)=>!SS||kk===3||a+b+1<D&&(go(a+1,b,rr,SS,kk)||go(a,b+1,rr,SS,kk));
   const t=G[a][b].C;const ans=tail(r,S&t[0],k)&&tail(r,S&t[1],k|1)&&tail(r,S&t[2],k|2)&&(!r||tail(r-1,S,k));cache.set(K,ans);return ans;}
 function fixed(a,b,L,word,found){
   if(L.length===D){const ok=[1,2].every(c=>{const m=Array(e+2).fill(0n);m[0]=full;for(const A of L)for(let k=e+1;k>0;k--)m[k]|=m[k-1]&A.C[c];return m[e+1]===full;});if(ok)found.push(word);return;}
   fixed(a+1,b,[...L,G[a+1][b]],word+"7",found);fixed(a,b+1,[...L,G[a][b+1]],word+"Q",found);
 }
 const F=[]; fixed(0,0,[G[0][0]],"",F);
 return {D,e,ad:go(0,0,e,full,0),fixed:F,states:cache.size};
}
const rows=[]; for(let e=0;e<=2;e++){let firstA=null;for(let D=1;D<=16;D++){
  const r=both(D,e); if(r.ad&&!firstA)firstA=D;if(r.fixed.length){rows.push({e,a:firstA,f:D,w:r.fixed[0],n:r.fixed.length});break;}
}}return rows;
})();
const bothInfer=(()=>{
function both(D,e){
 const Z=red([2n,-1n]),W=red([20n,3n]),width=red([4n,1n]),phase=red([2n,1n]);
 const U=powers(Z,D),V=powers(W,D),seams=[],G=[];
 for(let a=0;a<D;a++){G[a]=[];for(let b=0;b<D-a;b++){
  const lo=rs(U[a],V[b]),hi=rs(lo,width),l2=rs(lo,phase),h2=rs(hi,phase);G[a][b]={lo,hi,l2,h2};seams.push(lo,hi,l2,h2);
 }}
 seams.sort(cmp);const ss=seams.filter((x,i)=>!i||cmp(seams[i-1],x));const N=2*ss.length,full=(1n<<BigInt(N))-1n;
 const ix=z=>ss.findIndex(x=>!cmp(x,z));
 function interval(lo,hi){let a=2*ix(lo),b=2*ix(hi),m=0n;for(let i=(a+1)%N;i!==b;i=(i+1)%N)m|=1n<<BigInt(i);return m;}
 for(const G0 of G)for(const t of G0){t.C=[interval(t.lo,t.hi),interval(t.l2,t.h2)];t.C.unshift(full^(t.C[0]|t.C[1]));}
 const cache=new Map(); const seen=[]; function certified(S,k,er){for(const t of er)for(const c of [1,2])if(!(S&(full^t.C[c])))k|=c;return k;}
 function go(a,b,r,S,k,er=[]){k=certified(S,k,er);if(!S||k===3)return true;if(a+b>=D)return false;const K=[a,b,r,S,k,er.map(x=>x.lo.join()).join(';')].join();if(cache.has(K))return cache.get(K);
   const tail=(rr,SS,kk,ee=er)=>!SS||certified(SS,kk,ee)===3||a+b+1<D&&(go(a+1,b,rr,SS,kk,ee)||go(a,b+1,rr,SS,kk,ee));
   const t=G[a][b].C;const ans=tail(r,S&t[0],k)&&tail(r,S&t[1],k|1)&&tail(r,S&t[2],k|2)&&(!r||tail(r-1,S,k,[...er,G[a][b]]));cache.set(K,ans);return ans;}
 function fixed(a,b,L,word,found){
   if(L.length===D){const ok=[1,2].every(c=>{const m=Array(e+2).fill(0n);m[0]=full;for(const A of L)for(let k=e+1;k>0;k--)m[k]|=m[k-1]&A.C[c];return m[e+1]===full;});if(ok)found.push(word);return;}
   fixed(a+1,b,[...L,G[a+1][b]],word+"7",found);fixed(a,b+1,[...L,G[a][b+1]],word+"Q",found);
 }
 const F=[];
 return {D,e,ad:go(0,0,e,full,0),fixed:F,states:cache.size};
}
const rows=[];for(let e=0;e<=3;e++)for(let D=1;D<=15;D++){let r=both(D,e);if(r.ad){rows.push([e,D,r.states]);break;}}return rows;})();
const slim=x=>x.map(y=>[y.e,y.ad??y.a,y.D??y.f]);
if(JSON.stringify(slim(either))!=="[[0,3,3],[1,6,6],[2,7,8],[3,9,10],[4,10,11]]"||JSON.stringify(slim(bothLive))!=="[[0,6,6],[1,9,12],[2,10,15]]"||JSON.stringify(bothInfer.map(x=>x.slice(0,2)))!=="[[0,6],[1,6],[2,8],[3,9]]")throw Error("budget mismatch");
console.log(slim(either),slim(bothLive),bothInfer);
```
