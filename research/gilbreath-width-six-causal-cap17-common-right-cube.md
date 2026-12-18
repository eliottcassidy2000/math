# Width six: exact causal cap 17, even with the full right boundary public

Continue [Heraclitus's causal decision tree](https://github.com/eliottcassidy2000/math/blob/690982bb310a850b1fd5c078affc5bed432b33ee/research/heraclitus-gilbreath-causal-boundary-probe-exact-caps.md) and [Weil's width-six fixed-drive cap 19](https://github.com/eliottcassidy2000/math/blob/734f575ddda63283e64bfc0cab03b2f995f503c0/research/weil-gilbreath-mixed-sign-probe-caps-width-five-six.md). With old heights 0–3, alternating positive probes odd/even/odd/even/odd, and the same ten-append horizon, the exact width-six causal cap is **17**, and giving the observer the entire old right boundary in advance cannot improve it. At width five public lookahead helped; at width six there is instead a single common-right-boundary obstruction.

**Lower certificate.** Use the 32 strips `{0,2}^5 × {1}`. Their old right boundary is all ones and their old left boundaries are distinct. The latter is also a Pascal-matrix fact: the first five left entries, divided by two, are the first five XOR difference apices of the zero-or-two tape and form an invertible triangular transform. Only the first five probes reach the output in ten appends. The outputs available to choose those five are identical on all 32 strips. Thus every adaptive strategy has one ordinary five-probe word on this cube. The replay checks all 8^5=32,768 allowable words under cap 16; none separates the left records. This also disproves any cap-16 strategy with arbitrary early access to the right boundary. It does not show identifiability failure at a longer horizon: 3,594 of the words already lead to 32 distinct internal states after their fifth probe, despite failing the deadline.

**Upper certificate.** At cap 17 recursively group the possible strips by the right-boundary prefix actually observed. At each node, accept a probe iff every possible next prefix admits a continuation. At the terminal node test that a common complete output never carries two different left boundaries. This is exact by finite propagation: at time t<5 the read at the far end is exactly the next old right-boundary entry. The lexicographically first successful first probes for initial far-end values 0,1,2,3 are 13,15,13,13. The replay constructs all later choices and verifies their output separation.

This is a deadline result for synthetic half-gap probes, not an upper bound on prime gaps or a proof of Gilbreath. In the [Witt contextual calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56dcf090bb270ded64d30d994488b9ef17a895ef/sources/witt-symmetric-collision-contextual-top-pairing-digit-blocks.md), a genuine quotient identifies states under every later product. Here some failed readouts are only under-resolved because the horizon cuts off later probes; they must not be merged as states. Likewise the [cap-three universal-drive obstruction](https://github.com/eliottcassidy2000/math/blob/6b0ba0b2651b11a468d8390a2d51c37f82d75623/research/weil-gilbreath-cap-three-linear-pairwise-no-universal-drive.md) is stronger in time but uses a different cap.

```js


function instance(k,H){
 const bins=[];let ids=0;for(let num=0;num<(H+1)**k;num++){let m=num,s=[];for(let j=0;j<k;j++){s.push(m%(H+1));m=Math.floor(m/(H+1));}let q=s,L=[],R=[];while(q.length){L.push(q[0]);R.push(q.at(-1));q=q.slice(1).map((v,i)=>Math.abs(v-q[i]));}bins.push({s,L:L.join(),R,id:ids++});}
 function split(list,n){const t=new Map();for(const u of list){const q=u.R.slice(0,n).join();if(!t.has(q))t.set(q,[]);t.get(q).push(u);}return [...t.values()];}
 function run(s,x){let c=s.slice(),o=[];for(let t=0;t<2*k-2;t++){for(let j=k-1;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[t]??1)-c[0]);if(t>=k-1)o.push(c[k-1]);}return o.join();}
 function solved(list,x){const seen=new Map();for(const {s,L,R} of list){const z=R.join()+"/"+run(s,x);if(seen.has(z)&&seen.get(z)!==L)return false;seen.set(z,L);}return true;}
 function find(cap,p,mode,detail=false){
  function rec(list,x){const t=x.length;if(t===k-1)return solved(list,x)?true:null;
   for(let y=p<0?1:((p>>t)&1?1:2);y<=cap;y+=p<0?1:2){const tasks=mode==="causal"?split(list,t+2):[list],a=[];let ok=true;
    for(const task of tasks){const v=rec(task,[...x,y]);if(v===null){ok=false;break;}if(detail)a.push([task[0].R.slice(0,t+2).join(),v]);}if(ok)return detail?[y,Object.fromEntries(a)]:true;
   }
   return null;
  }const roots=mode==="public"?split(bins,k):mode==="causal"?split(bins,1):[bins];const out={};for(const r of roots){const a=rec(r,[]);if(a===null)return detail?{fail:r[0].R.slice(0,mode==="public"?k:1),n:r.length}:false;if(detail)out[r[0].R.slice(0,mode==="public"?k:1).join()]=a;}return detail?out:true;
 }
 return {find};
}


const cube=Array.from({length:32},(_,i)=>[...Array.from({length:5},(_,j)=>2*((i>>j)&1)),1]);
const left=new Set();
for(const s of cube){let row=s.slice(),L=[],R=[];while(row.length){L.push(row[0]);R.push(row.at(-1));row=row.slice(1).map((u,i)=>Math.abs(u-row[i]));}
 if(String(R)!=="1,1,1,1,1,1")throw Error("right");left.add(String(L));
}
if(left.size!==32)throw Error("left");
let maxOutputs=0, fullStates=0;
for(let mask=0;mask<32768;mask++){
 const x=Array.from({length:5},(_,j)=>1+(j%2)+2*((mask>>(3*j))&7));
 const y=new Set(), states=new Set();
 for(const s of cube){const c=s.slice(),out=[];for(let t=0;t<10;t++){for(let j=5;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[t]??1)-c[0]);if(t===4)states.add(String(c));if(t>=5)out.push(c[5]);}y.add(String(out));}
 if(y.size===32)throw Error("lower witness fails");
 maxOutputs=Math.max(maxOutputs,y.size);
 if(states.size===32)fullStates++;
}
if(fullStates!==3594)throw Error("state census");
const P=instance(6,3).find(17,21,"causal",true);
const first=Object.values(P).map(z=>z[0]);
if(String(first)!=="13,15,13,13")throw Error("upper policy");
console.log({maxOutputs,fullStates,first});

```


## Minimal lower certificate inside the common-right cube

One does not need all 32 strips. Encode a strip by the five-bit integer formed from its first five entries divided by two, leftmost bit least significant. The masks **3, 4, 5, 6, 7, 13, 18, 20, 22, 24, 25, 26, 27, 28, 29, 30** already defeat every word at cap 16. Sixteen is minimal *within this cube*. This is not a claim about minimal certificates from another right-boundary class.

For every candidate drive, keep the list of pairs it fails to separate. A certificate must include both ends of at least one such pair for every list. Drives with exactly one collision force eight vertices outright. After their covered lists are removed and equivalent lists identified, 684 distinct obligations remain. At an uncovered list, branch on one of its inclusion-minimal sets of still-missing endpoints; this covers all possible completions. The cap-15 size search exhausts 54 distinct candidate sets. This is an arc-pair covering problem on the same marked strip vertices; keeping only individual posterior sizes would lose the locking information.

```js

const cube=Array.from({length:32},(_,i)=>[...Array.from({length:5},(_,j)=>2*((i>>j)&1)),1]);
function obs(a,x){const c=a.slice();let z=0;for(let i=0;i<10;i++){for(let j=5;j>0;j--)c[j]=Math.abs(c[j-1]-c[j]);c[0]=Math.abs((x[i]??1)-c[0]);if(i>=5)z=z*32+c[5];}return z;}
let jobs=new Map(),forced=0;for(let mask=0;mask<32768;mask++){const x=Array.from({length:5},(_,j)=>1+(j%2)+2*((mask>>3*j)&7));let S=new Map(),E=[];for(let j=0;j<32;j++){let z=obs(cube[j],x);for(const i of S.get(z)??[])E.push((1<<i)|(1<<j));if(!S.has(z))S.set(z,[]);S.get(z).push(j);}if(E.length===1)forced|=E[0];E.sort((x,y)=>x-y);jobs.set(String(E),E);}
jobs=[...jobs.values()].filter(E=>!E.some(e=>(e&forced)===e));
let calls=0;const seen=new Set(),w=[3,4,5,6,7,13,18,20,22,24,25,26,27,28,29,30].reduce((z,i)=>z|(1<<i),0);if(jobs.some(E=>!E.some(e=>(e&w)===e)))throw Error('16-strip witness');
function pop(m){m>>>=0;m=m-((m>>>1)&0x55555555);m=(m&0x33333333)+((m>>>2)&0x33333333);return (((m+(m>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
function dfs(M){if(seen.has(M))return false;seen.add(M);calls++;let lim=15-pop(M),best=null;for(const E of jobs){if(E.some(e=>(e&M)===e))continue;
const r=[...new Set(E.map(e=>e&~M).filter(e=>pop(e)<=lim))];if(!r.length)return false;
const minim=r.filter(e=>!r.some(f=>f!==e&&(f&e)===f));if(!best||minim.length<best.length)best=minim;}
if(!best)return true;return best.some(e=>dfs(M|e));}
if(jobs.length!==684||pop(forced)!==8||dfs(forced)||calls!==54)throw Error('lower check');
```
