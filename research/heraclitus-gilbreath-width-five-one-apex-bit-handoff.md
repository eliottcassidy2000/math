# One late apex bit achieves the full width-five Gilbreath handoff saving

This refines the [causal/public-right cap comparison](https://github.com/eliottcassidy2000/math/blob/690982bb310a850b1fd5c078affc5bed432b33ee/research/heraclitus-gilbreath-causal-boundary-probe-exact-caps.md)
and the [full-edge handoff deadlines](https://github.com/eliottcassidy2000/math/blob/954fdd1e7baa7e3a6cba7f5948dd0b2ae0274e58/research/gilbreath-boundary-reveal-deadlines-width-seven-eight.md).
Use a width-five strip with heights 0,...,3, four useful probes of
parities odd/even/odd/even, and the eight-append deadline.
The ordinary causal minimum cap is 13, while the public-right
minimum is 12. Write R_0,...,R_4 for the old right boundary.
Naturally R_j arrives after j appends and R_4 is the old apex.

**Exact result.** One bit, [R_4=1], disclosed after the second
probe (before the third), is enough to reach cap 12. Even the entire
old right boundary disclosed after the third probe does not reach
cap 12. In particular the one-bit policy attains both the smallest
possible number of extra bits and the latest possible handoff time.

There are 28 nontrivial binary predicates of a single right
coordinate R_1,...,R_4 up to complement (normalize the predicate
to be zero on height 0). For each of the handoff times zero, one,
and two, exactly four work at cap 12: the predicates of R_4
which give 0 and 1 opposite answers. The values assigned at 2 and 3
do not affect feasibility. No predicate of the first four right
entries alone is enough, even if its alphabet is unlimited.

## A two-record conflict

Take the right records (1,1,1,1,0) and (1,1,1,1,1).
Before all four useful probes are chosen, the naturally read
prefixes are identical. If an extra hint gives the same value
on both, the four probes must be identical on the two classes.
Among the 1,296 alternating words of cap 12, 356 solve the first
class alone, two solve the second alone, 938 solve neither, and
zero solve both. The classes have respectively 15 and 16 physical
strips (four and sixteen distinct left boundaries). The two
classes can be told apart by their eventual apex reads. The
conflict is that this happens too late to choose any useful probe.

The timing lower bound is separate: the exhaustive decision tree
rules out a full-right grant after the third probe. At each stage
the tree tries every permitted probe and branches only on the
observations already available. It represents the next driven row
by repeated absolute subtraction down the left boundary. Channels
are keyed by the right record and the already read delayed outputs.
Two states in a channel that have different initial boundaries but
the same driven row can never diverge; discarding singleton
channels is also exact. The winning bit policy was separately
replayed by full strip updates on all 1,024 initial strips, giving
804 distinct boundary records and 804 distinct transcripts
including the hint.

## Replay of the handoff census

~~~js

function instance(k,H) {
 const rights=[], ids=new Map(), bins=[], sig=new Set();
 for(let n=0;n<(H+1)**k;n++){
  let a=[],x=n;for(let j=0;j<k;j++){a.push(x%(H+1));x=Math.floor(x/(H+1));}
  let L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
  const s=R.join()+"/"+L.join();if(sig.has(s))continue;sig.add(s);
  const key=R.join();if(!ids.has(key)){ids.set(key,rights.length);rights.push(R);}
  const r=ids.get(key);bins.push({r,g:r,A:L});
 }
 function solve(C,grant,hint,save=false) {
  const hints=rights.map((r,i)=>hint(r,i));
  function key(r,t) {return rights[r][t]+"|"+(t>=grant?hints[r]:"");}
  const roots=new Map();
  for(const o of bins){const z=key(o.r,0);if(!roots.has(z))roots.set(z,[]);roots.get(z).push(o);}
  let nodes=0;
  function rec(U,j){
   if(!U.length)return true; nodes++;
   for(let y=j%2?2:1;y<=C;y+=2){
    const groups=new Map();let bad=false;
    for(const {r,g,A} of U){
     let B=[],z=y,v=0;for(const a of A){z=Math.abs(z-a);B.push(z);v=v*(C+1)+z;}
     const p=(C+1)*g+z;let G=groups.get(p);
     if(!G)groups.set(p,G=[]);
     else if(j===k-2||G.some(o=>o.v===v)){bad=true;break;}
     G.push({r,A:B,v});
    }
    if(bad)continue;
    if(j===k-2)return save?{y}:true;
    const branches=new Map();let gi=0;
    for(const G of groups.values()){
     if(G.length===1)continue;
     const p=key(G[0].r,j+1);if(!branches.has(p))branches.set(p,[]);
     const W=branches.get(p);for(const t of G)W.push({r:t.r,g:gi,A:t.A});gi++;
    }
    const child={};for(const [p,W] of branches){const z=rec(W,j+1);if(!z){bad=true;break;}if(save)child[p]=z;}
    if(!bad)return save?{y,child}:true;
   }
   return false;
  }
  const tree={};for(const [p,W] of roots){const z=rec(W,0);if(!z)return {ok:false,nodes,fail:p};if(save)tree[p]=z;}
  return {ok:true,nodes,tree:save?tree:null};
 }
 return {solve};
}

const {solve}=instance(5,3);
const wins=[];
for(let j=0;j<4;j++)for(let i=1;i<=4;i++)for(let mask=1;mask<=7;mask++){
 const hint=R=>R[i]===0?0:(mask>>(R[i]-1))&1;
 if(solve(12,j,hint).ok)wins.push([j,i,mask]);
}
const expect=[0,1,2].flatMap(j=>[1,3,5,7].map(mask=>[j,4,mask]));
if(JSON.stringify(wins)!==JSON.stringify(expect))throw Error("bit census");
for(let j=0;j<=4;j++)
 if(solve(12,j,(_,r)=>r).ok!==(j<=2))throw Error("full deadline");
if(solve(11,0,(_,r)=>r).ok)throw Error("full lower cap");
const hint=R=>+(R[4]===1),a=solve(12,2,hint,true);
if(!a.ok)throw Error("missing policy");
const seen=new Map(),states=new Set(),groups=[[],[]];
for(let n=0;n<1024;n++){
 let s=[],m=n;for(let i=0;i<5;i++){s.push(m%4);m>>=2;}
 let v=s,L=[],R=[];while(v.length){L.push(v[0]);R.push(v.at(-1));v=v.slice(1).map((w,i)=>Math.abs(w-v[i]));}
 const truth=L.join()+"/"+R.join();states.add(truth);
 if(R.slice(0,4).every(z=>z===1)&&R[4]<2)groups[R[4]].push([s,L.join()]);
 let node=a.tree[R[0]+"|"],out=[s.at(-1)];
 for(let j=0;j<8;j++){
  const y=j<4?(node?.y??(j%2?2:1)):1;
  if(j<4&&(y<1||y>12||y%2!==((j+1)%2)))throw Error("illegal probe");
  s=[Math.abs(y-s[0]),...s.slice(1).map((w,i)=>Math.abs(w-s[i]))];
  out.push(s.at(-1));if(j<3)node=node?.child?.[s.at(-1)+"|"+(j+1>=2?hint(R):"")];
 }
 const key=hint(R)+"/"+out.join();
 if(seen.has(key)&&seen.get(key)!==truth)throw Error("physical replay");
 seen.set(key,truth);
}
if(seen.size!==804||states.size!==804)throw Error("wrong census");
function passes(g,w){
 const seen=new Map();for(const [original,L] of g){let s=original,out=[];
  for(let j=0;j<8;j++){const y=w[j]??1;s=[Math.abs(y-s[0]),...s.slice(1).map((z,i)=>Math.abs(z-s[i]))];out.push(s.at(-1));}
  const sig=out.join();if(seen.has(sig)&&seen.get(sig)!==L)return false;seen.set(sig,L);
 }return true;
}
let h=[0,0,0,0];for(let a=1;a<12;a+=2)for(let b=2;b<=12;b+=2)
 for(let c=1;c<12;c+=2)for(let d=2;d<=12;d+=2){
  const w=[a,b,c,d];h[+passes(groups[0],w)+2*passes(groups[1],w)]++;
 }
if(h.join()!=="938,356,2,0")throw Error("two-class witness");
console.log({wins:wins.length,transcripts:seen.size,h});
~~~

This prices a single extra read on a synthetic strip at a fixed deadline.
It does not choose or assume a prime-gap continuation.
