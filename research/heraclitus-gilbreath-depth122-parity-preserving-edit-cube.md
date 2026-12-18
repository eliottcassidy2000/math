# The 32-append Gilbreath witness has a three-edit interaction

This extends the [one-coordinate aperture](https://github.com/eliottcassidy2000/math/blob/ab2d8e808c835d99a689d4b864c94230005042de/research/gilbreath-32-append-witness-one-coordinate-integer-aperture.md) of the named moving window starting at 721,387,999 in the [billion-scale prime scan](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md). All edits are to its **formed integer row at depth 122**, not to a claimed prime realization. Index positions from 0. Write z_j=1 to add 2 at position j and 0 to leave it unchanged. Freeze 0–3, 5 and 6; independently edit any of the other 28 positions. Every word then has the same first three apices (1,10,10) and exactly the same complete binary parity triangle.

## A complete 28-bit stress test

In the whole cube the only first cool lengths after 123 are these:

| First cool length | Edit sets | Fraction |
|---:|---:|---:|
| 139 | 8,388,608 | 1/32 |
| 140 | 65,536 | 1/4096 |
| 141 | 196,608 | 3/4096 |
| 156 | 259,784,704 | 991/1024 |

Every single edit and **all 378 pairs** leave the first return at 156. Exactly one of the 3,276 three-edit choices breaks it, namely raising positions **7, 8, 10**. It returns at 139, seventeen lengths sooner. This is a genuine joint integer effect, not a changed parity tape. There is no larger delay anywhere in this cube, even though the unrestricted one-coordinate aperture can make a word stay hot through 156.

The entire event at 139 is the cylinder
`z_4=z_9=0, z_7=z_8=z_10=1`.
For 140 and 141, impose the common condition `z_8=z_10=z_12=z_15=1, z_9=z_11=z_13=z_14=z_16=0`. Then:
- 140 occurs iff additionally `z_4=z_7=z_17=1`.
- 141 occurs iff additionally `z_17=0` and `(z_4=1 or z_7=0)`.

All other edit sets return at 156. In particular the last sixteen sites do not affect the return time anywhere inside this restricted cube; this does not say they are irrelevant under larger edits.

These are exact decision diagrams on named bits. Negative integers encode constant values, leaves are the actual apex heights, and a decision node chooses whether that site gets +2. To apply absolute difference, recurse over the subfunctions at the first variable either parent still reads. Merge identical children and intern triples (variable, low, high). Induction gives all exact integer values for all configurations; no numeric floating approximation or sampling is involved. To find first returns, intersect the hot tests along horizons and use the count lost at each intersection. The check uses only 2911 interned nodes. The printed first-return cylinders also prove the claimed minimal three-edit witness directly.

```js
function diagram(row,ed){
 const V=[],L=[],H=[],tab=Array.from({length:ed.length},()=>new Map()), mk=(v,l,h)=>{if(l===h)return l;const key=l+","+h;let i=tab[v].get(key);if(i!==undefined)return i;i=V.length;V.push(v);L.push(l);H.push(h);tab[v].set(key,i);return i;};
 let D=new Map();
 function diff(a,b){if(a===b)return ~0;if(a<0&&b<0)return ~Math.abs(a-b);if(a>b)[a,b]=[b,a];const key=a+","+b;let z=D.get(key);if(z!==undefined)return z;
 const i=Math.min(a<0?Infinity:V[a],b<0?Infinity:V[b]);
 z=mk(i,diff(a>=0&&V[a]===i?L[a]:a,b>=0&&V[b]===i?L[b]:b),diff(a>=0&&V[a]===i?H[a]:a,b>=0&&V[b]===i?H[b]:b));
 if(V.length>1700000||D.size>5700000)throw Error("diagram cap");D.set(key,z);return z;
 }
 function and(a,b){if(a===~0||b===~0)return ~0;if(a===~1)return b;if(b===~1||a===b)return a;const k=a+","+b;let z=And.get(k);if(z!==undefined)return z;
 const i=Math.min(V[a],V[b]);z=mk(i,and(V[a]===i?L[a]:a,V[b]===i?L[b]:b),and(V[a]===i?H[a]:a,V[b]===i?H[b]:b));And.set(k,z);return z;}
 let And=new Map(), Hot=new Map(), N=ed.length;
 function hot(a){if(a<0)return ~(~a>1?1:0);if(Hot.has(a))return Hot.get(a);const x=mk(V[a],hot(L[a]),hot(H[a]));Hot.set(a,x);return x;}
 const count=(a)=>{const m=new Map();function f(x,d){if(x<0)return (~x)*2**(N-d);if(!m.has(x))m.set(x,f(L[x],V[x]+1)+f(H[x],V[x]+1));return 2**(V[x]-d)*m.get(x);}return f(a,0);};
 let A=row.map((x,j)=>{const i=ed.indexOf(j);return i<0?~x:mk(i,~x,~(x+2));});
 let live=~1,last=2**N,hist={},cubes={};
 function negate(a){return a<0?(a===~0?~1:~0):mk(V[a],negate(L[a]),negate(H[a]));}
 function dump(a){const out=[];function step(z,p){if(z<0){if(z===~1)out.push(p);return;}step(L[z],[...p,[ed[V[z]],0]]);step(H[z],[...p,[ed[V[z]],1]]);}step(a,[]);return out;}
 for(let j=0;j<row.length;j++){
  if(j>=1){const prev=live, filter=hot(A[0]);live=and(live,filter);const cur=count(live);if(cur<last){hist[j+123]=last-cur;if(j+123<150)cubes[j+123]=dump(and(prev,negate(filter)));}last=cur;}
  D=new Map();And=new Map();Hot=new Map();A=A.slice(1).map((x,i)=>diff(A[i],x));
 }
 return {hist,still:last,nodes:V.length,cubes};
}
const row=[1,11,11,15,16,0,1,1,1,0,1,0,1,0,0,1,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,0,1,1], ed=[4,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33];
const r=diagram(row,ed);
if(JSON.stringify(r.hist)!=="{\"139\":8388608,\"140\":65536,\"141\":196608,\"156\":259784704}"||r.still!==0)throw Error("wrong totals");
if(JSON.stringify(r.cubes)!=="{\"139\":[[[4,0],[7,1],[8,1],[9,0],[10,1]]],\"140\":[[[4,1],[7,1],[8,1],[9,0],[10,1],[11,0],[12,1],[13,0],[14,0],[15,1],[16,0],[17,1]]],\"141\":[[[4,0],[7,0],[8,1],[9,0],[10,1],[11,0],[12,1],[13,0],[14,0],[15,1],[16,0],[17,0]],[[4,1],[8,1],[9,0],[10,1],[11,0],[12,1],[13,0],[14,0],[15,1],[16,0],[17,0]]]}")throw Error("wrong cubes");

```

## Unbounded one-coordinate stress is qualitatively different

Let a single named site be replaced by arbitrary integer x≥0, keeping all others at their original heights. Sites 4 through 33 are eligible (so the observed opening remains unchanged). There are **17** sites at which at least one replacement stays hot through 156. At twelve of them this remains true for all sufficiently large x, with the exact final ray starting at (site, x)
`4:52, 8:67, 12:47, 13:32, 16:66, 20:40, 24:40, 25:37, 26:57, 28:35, 32:27, 33:21`.
At seven other sites, arbitrarily large replacements still give **first** cool length 156, indeed all x above the ray start:
`21:34, 22:40, 23:33, 27:47, 29:31, 30:37, 31:28`.
This compares tails of two disjoint outcomes; some rays have isolated smaller exceptions, computed by the interval replay.

There is a useful general tail mechanism. After finitely many bends each integer-affine cell has slope zero or one. For a single moving coordinate the slope vectors follow absolute difference starting at a single one, hence obey Pascal mod two exactly: the slope of the apex at depth t is `binom(t,j) mod 2`. Its zero slopes can nevertheless have large integer constants. For a general height cap M on the fixed inputs, write the slope-one cells as x−B with B≥0 and slope-zero cells as constants C≥0. On taking the next row, opposite slopes create the new debt B+C; equal slopes give a constant |B−B'| or |C−C'|. If all debts and constants so far are bounded using the maximum in each row, an initial bound B₀=0, C₀=M gives B_t≤F_(t+1)M, C_t≤F_t M for t≥1. Here F₁=F₂=1. On x≥F_(t+1)M every comparison through depth t having unequal slopes has the claimed order (equality is harmless), by the same induction. Thus this is a safe analytic upper bound for the start of the affine tail, not a sharp threshold. The replay uses the exact one-coordinate bends instead of the bound.

```js
function audit(){
const row = [1,11,11,15,16,0,1,1,1,0,1,0,1,0,0,1,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,0,1,1];
function absDiff(f,g) {
  let i=0,j=0,r=[];
  function add(l,u,m,b) { if(l<=u){ const p=r.at(-1); if(p&&p[1]+1===l&&p[2]===m&&p[3]===b)p[1]=u;else r.push([l,u,m,b]);} }
  while(i<f.length && j<g.length) {
    const [l1,u1,m1,b1]=f[i], [l2,u2,m2,b2]=g[j];
    const l=Math.max(l1,l2),u=Math.min(u1,u2),m=m1-m2,b=b1-b2;
    if(l<=u) {
      if(!m) add(l,u,0,Math.abs(b));
      else if(m>0) {
        const q=Math.ceil(-b/m);
        add(l,Math.min(u,q-1),-m,-b); add(Math.max(l,q),u,m,b);
      } else {
        const q=Math.floor(-b/m);
        add(l,Math.min(u,q),m,b); add(Math.max(l,q+1),u,-m,-b);
      }
    }
    if(u1<=u2)i++;
    if(u2<=u1)j++;
  }
  return r;
}
function cold(f) {
  return f.flatMap(([l,u,m,b])=>{
    if(!m)return b<=1?[[l,u]]:[];
    if(m>0)u=Math.min(u,Math.floor((1-b)/m));
    else l=Math.max(l,Math.ceil((1-b)/m));
    return l<=u?[[l,u]]:[];
  });
}
function subtract(A,B){
  for(const [l,u] of B) A=A.flatMap(([s,t])=>
    u<s || t<l ? [[s,t]] :
      [...(s<l?[[s,l-1]]:[]),...(u<t?[[u+1,t]]:[])]);
  return A;
}

function point(j0){
 let f=row.map((v,i)=>[[0,Infinity,i===j0?1:0,i===j0?0:v]]);
 let live=[[0,Infinity]], before=null, compact=[], tails=[],peak=0, long=null;
 for(let j=0;j<row.length;j++){
  tails.push(f[0].at(-1));if(j>=1){
   if(j===33)before=live;
   const hit=cold(f[0]);live=subtract(live,hit);
   if(j===33)long=before.flatMap(([l,u])=>hit.flatMap(([a,b])=>Math.max(l,a)<=Math.min(u,b)?[[Math.max(l,a),Math.min(u,b)]]:[]));
  }
  for(const l of f)peak=Math.max(peak,l.length);
  f=f.slice(1).map((z,i)=>absDiff(f[i],z));
 }
 return {j:j0,v:row[j0],long,live,tails,peak};
}
return Array.from({length:30},(_,k)=>point(k+4));

}
const a=audit();
function rays(key){return a.filter(o=>o[key].length&&o[key].at(-1)[1]===Infinity).map(o=>[o.j,o[key].at(-1)[0]]);}
if(JSON.stringify(rays("live"))!=="[[4,52],[8,67],[12,47],[13,32],[16,66],[20,40],[24,40],[25,37],[26,57],[28,35],[32,27],[33,21]]"||JSON.stringify(rays("long"))!=="[[21,34],[22,40],[23,33],[27,47],[29,31],[30,37],[31,28]]"||a.filter(o=>o.live.length).length!==17)throw Error("wrong rays");

```

None of these observations proves a return estimate for new consecutive-prime windows or for the prime-2 wall.
