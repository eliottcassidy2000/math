# Exact Gilbreath right-boundary obstructions at widths seven and eight

At heights 0–3, with positive alternating odd/even probes and deadline 2k−2, the [known public caps](https://github.com/eliottcassidy2000/math/blob/4978bf4cb6b88c9618a4145887abcff1c7d29905/research/gilbreath-width-eight-fixed-cap-and-bounded-lookahead-staircases.md) are 16 and 22 for widths seven and eight. The old right boundary is given upfront in that model.

At width seven and cap 15, exactly **two of 2,298** public right-edge classes fail. Their exact right edges and strips are:

| Right edge | Full strip family |
|---|---|
| (0,2,1,0,1,0,1) | {1,3}⁵ × {2} × {0} |
| (2,0,1,0,1,0,1) | {1,3}⁵ × {2} × {2} |

Each has 32 distinct left records. Matching strips in the two families have identical left edge: the last entry changes only the rightmost first difference, from 2 to 0, and the preceding first difference is always 1, so the entire second difference row is unchanged. Therefore the two public obstruction problems are identical. The smallest single-right-edge cap-15 certificate has **20 strips**. Encode each prefix in {1,3}⁵ by five bits (3 is 1, leftmost bit least significant). One minimal list is:

    2, 3, 4, 6, 9, 11, 13, 14, 15, 17, 18, 19, 20, 21, 23, 24, 26, 28, 29, 30

At width eight and cap 21, exactly **one of 5,608** public right-edge classes fails: (2,1,1,1,1,1,1,1), whose family is {1,3}⁷ × {2}, with 128 distinct left records. The smaller-width comparison is the [width-six public obstruction](https://github.com/eliottcassidy2000/math/blob/86297f1df76a8b2345bde1756473433ea23780e7/research/gilbreath-width-six-unique-common-right-obstruction.md).

The last failing lookahead levels have sparse obstructions too. At width seven, cap 16 and four extra outputs, only the two initial prefixes (0,2,1,0,1) and (2,0,1,0,1) fail, each containing 54 boundary pairs. At width eight, cap 23 and three extra outputs, only prefix (2,1,1,1) fails, containing 390 pairs. These counts do not claim minimum certificates spanning several different right edges.

## Why the minimal certificate search is exact

Each of the 175,616 cap-15 words on the width-seven cube gives a list of edges between strips whose entire read agrees. A certificate must contain both ends of some edge in every list. Single-edge lists force nine vertices. Remove the obligations already met by these vertices and deduplicate, leaving 5,516 lists. At an unmet list, for each possible edge compute its missing endpoints. It suffices to branch over inclusion-minimal such sets, since every certificate contains at least one of them. The exact search rules out size 19 and finds size 20. This is an information-based obstruction at the stated deadline, not an irreversible merger or prime-side height fence.

## Replays

The first replay uses the rotated strip-state recurrence with branch keys that enforce the chosen quantity of lookahead. It collects all failed initial classes rather than stopping at the first. It rejects a continuation only for a proven collision in identical future states or after the output deadline.

```js


function solve(k,H,C,mode,par=1,look=0) {
 let roots=new Map(), sig=new Set(), full=new Map(), seqs=[];
 let nd=0, runs=0;
 for(let i=0;i<(H+1)**k;i++){let v=i,A=Array.from({length:k},()=>{let d=v%(H+1);v=(v-d)/(H+1);return d}),L=[],R=[];
  while(A.length){L.push(A[0]);R.push(A.at(-1));A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));}
  const sg=R.join()+"|"+L.join();if(sig.has(sg))continue;sig.add(sg);
  const key=R.join();if(!full.has(key)){full.set(key,full.size);seqs.push(R);}const r=full.get(key);
  const root=mode==="public"?r:mode==="causal"?R.slice(0,look+1).join():0;if(!roots.has(root))roots.set(root,[]);
  roots.get(root).push({r,g:r,A:L});
 }
 function rec(U,j,par0=par){
  nd++;if(U.length===0)return {fill:true};
  for(let y=((j+par0)%2===1?1:2);y<=C;y+=2){
   runs++;
   const groups=new Map();let reject=false;
   for(const {r,g,A} of U){
    let B=[],z=y;for(const a of A){z=Math.abs(z-a);B.push(z);}
    const key=(C+1)*g+z;let G=groups.get(key);if(!G)groups.set(key,G=[]);else if(j===k-2){reject=true;break;}
    const s=B.reduce((v,b)=>v*(C+1)+b,0);
    if(G.some(t=>t.s===s)){reject=true;break;}
    G.push({r,A:B,s});
   }
   if(reject)continue;
   if(j===k-2)return {y};
   const branches=new Map();let gnext=0;
   for(const G of groups.values()){
    if(G.length===1)continue;const branch=mode==="causal"?(seqs[G[0].r][j+look+1]??-1):0;if(!branches.has(branch))branches.set(branches.size===0&&mode!=="causal"?0:branch,[]);
    const L=branches.get(branch);for(const i of G)L.push({r:i.r,g:gnext,A:i.A});gnext++;
   }
   const child={};let ok=true;for(const [b,B] of branches){const a=rec(B,j+1,par0);if(!a){ok=false;break;}child[b]=a;}
   if(ok)return {y,child};
  }
  return null;
 }
 const tree={},failed=[],counts={};for(const [r,R] of roots){
  const A=rec(R,0);if(!A){failed.push({R:mode==="public"?seqs[r]:r,n:R.length});continue;} counts[R.length]=(counts[R.length]??0)+1;
  tree[mode==="public"?seqs[r].join():r]=A;
 }
 return {k,H,C,mode,nd,runs,records:sig.size,failed,counts};
}

function replay(batch,k,H,C,mode,look=0){
 const seen=new Map(),boundary=new Set();
 for(let i=0;i<(H+1)**k;i++){
  let n=i,s=Array.from({length:k},()=>{const a=n%(H+1);n=(n-a)/(H+1);return a;});
  let a=s.slice(),L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((t,i)=>Math.abs(t-a[i]));}
  const truth=L.join()+"/"+R.join();boundary.add(truth);
  let node=batch.tree[mode==="public"?R.join():mode==="causal"?R.slice(0,look+1).join():0],out=[s.at(-1)];
  for(let j=0;j<2*k-2;j++){
   const y=j<k-1?(node?.y??(j%2===0?1:2)):1;
   if(j<k-1&&(y<1||y>C||y%2!==(j+1)%2))throw [j,y];
   s=[y,...s].slice(1).map((v,i)=>Math.abs(v-(i===0?y:s[i-1])));
   out.push(s.at(-1));node=node?.child?.[mode==="causal"?(R[j+look+1]??-1):0];
  }
  const key=out.join();if(seen.has(key)&&seen.get(key)!==truth)throw [i,key,truth,seen.get(key)];seen.set(key,truth);
 }
 return {strips:(H+1)**k,boundaries:boundary.size,transcripts:seen.size};
}

for(const [k,C,mode,ell,count,n] of [[7,15,"public",0,2,32],[8,21,"public",0,1,128],
  [7,16,"causal",4,2,54],[8,23,"causal",3,1,390]]){
 const r=solve(k,3,C,mode,1,ell);
 if(r.failed.length!==count||r.failed.some(z=>z.n!==n))throw Error(JSON.stringify(r.failed));
 console.log(k,C,mode,ell,r.failed,Object.values(r.counts).reduce((a,b)=>a+b,0));
}
```

The second enumerates all collision lists for one cube and minimizes the vertex set.

```js
const r=(()=>{

const cube=Array.from({length:32},(_,i)=>[...Array.from({length:5},(_,j)=>1+2*((i>>j)&1)),2,0]);
const left=cube.map(s=>{let L=[],R=[];while(s.length){L.push(s[0]);R.push(s.at(-1));s=s.slice(1).map((v,j)=>Math.abs(v-s[j]));}
 if(R.join()!=="0,2,1,0,1,0,1")throw Error("right");return L;});
if(new Set(left.map(L=>L.join())).size!==32)throw Error("left");
const word=Array(6),mem=new Int32Array(7);
function obs(L){mem.set(L);let z=0;for(const x of word){let carry=x;for(let j=0;j<7;j++){carry=Math.abs(carry-mem[j]);mem[j]=carry;}z=z*16+carry;}return z;}
let jobs=new Map(),forced=0,drives=0;
function visit(t){
 if(t<6){for(let y=1+(t&1);y<=15;y+=2){word[t]=y;visit(t+1);}return;}
 drives++;
 const S=new Map(),E=[];
 for(let j=0;j<32;j++){const z=obs(left[j]);let v=S.get(z);if(!v)S.set(z,v=[]);for(const i of v)E.push((1<<i)|(1<<j));v.push(j);}
 if(!E.length)throw Error("cap 15 succeeds");
 if(E.length===1)forced|=E[0];
 E.sort((x,y)=>x-y); jobs.set(E.join(),E);
}
visit(0);
const all=jobs.size;
jobs=[...jobs.values()].filter(E=>!E.some(e=>(e&forced)===e));
function pop(m){m>>>=0;m=m-((m>>>1)&0x55555555);m=(m&0x33333333)+((m>>>2)&0x33333333);return (((m+(m>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
let calls=0,sol,log=[];
for(let cap=pop(forced);cap<=32;cap++){
 const seen=new Set();
 function dfs(M){if(seen.has(M))return false;seen.add(M);calls++;
  let lim=cap-pop(M),best=null;
  for(const E of jobs){
   if(E.some(e=>(e&M)===e))continue;
   const r=[...new Set(E.map(e=>e&~M).filter(e=>pop(e)<=lim))];if(!r.length)return false;
   const minim=r.filter(e=>!r.some(f=>f!==e&&(f&e)===f));if(!best||minim.length<best.length)best=minim;
  }
  if(!best){sol=M;return true;}return best.some(e=>dfs(M|e));
 }
 const ok=dfs(forced);log.push([cap,seen.size]); if(ok)break;
}
return {drives,all,jobs:jobs.length,forced:Array.from({length:32},(_,i)=>i).filter(i=>forced>>i&1),log,calls,witness:Array.from({length:32},(_,i)=>i).filter(i=>sol>>i&1)};

})();
if(JSON.stringify(r)!=="{\"drives\":175616,\"all\":79961,\"jobs\":5516,\"forced\":[2,4,6,9,15,21,24,26,30],\"log\":[[9,1],[10,1],[11,3],[12,5],[13,9],[14,15],[15,29],[16,55],[17,92],[18,166],[19,294],[20,418]],\"calls\":1088,\"witness\":[2,3,4,6,9,11,13,14,15,17,18,19,20,21,23,24,26,28,29,30]}")throw Error("minimum certificate mismatch");
```
