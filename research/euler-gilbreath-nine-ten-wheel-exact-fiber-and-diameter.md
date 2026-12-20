# The nine- and ten-test seed panels hide different amounts of raw information

The [exact zero-read certificates](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) produce the same row 110. The wheel graphs still admit very different raw tapes. Using all 262,144 supplied bands and parities and only the start prime 3:

| panel | Nontrivial independent path segments | Largest segment path count | log₂ of exact tape count | Maximum changed raw gaps from true tape |
|---|---:|---:|---:|---:|
| 9 tests, largest 1409 | 26,110 | 110 | 35,162.17617… | **56,512** |
| 10 tests, largest 1223 | 20,306 | 24 | 24,679.44489… | **42,234** |

Both wheel graphs infer the terminal prime 3,681,151 without supplying it. The maximum distances are attained, not just upper bounds. In particular, using Shannon's exact decision-diagram result, the same seed can occur on a linked competitor differing at 56,512 raw gaps, despite both endpoints agreeing. Neither model requires actual prime adjacency of the candidate completions.

## Proof and replay

Build the same reachable position graph and remove paths that cannot reach a terminal layer. Split at every layer with exactly one live position. The path choices in separate segments are independent, since their concatenations always meet at the one named position. Hence the exact global fiber size is the product of local path counts. Inside a segment compute at every vertex the number of paths reaching it and the maximum Hamming distance from the reference prefix reaching it. At a merge take the sum of path counts and the maximum of competing distances. Both updates are exact by induction. The sum of the local maxima is achievable by putting together maximizing paths.

The prime sieve creates the bands and records the reference (needed for distance, not for path counts). No checkpoint or reference magnitudes are used in building the graph. The printed histogram cnt gives the exact multiplicative factorization of each path count as ∏ k^cnt[k]. These counts compare information retained by the two panels, not the number of true prime tapes.

```js

const N=262144,P=[],F=new Uint8Array(3700000);
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
const G=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=G.map(x=>x<3?x:x-((x-3)&2)),alt=G.map(x=>+(x>=3));
function run(cut){
const ok=new Uint8Array(5000000).fill(1);for(let p of P)if(cut.includes(p))for(let j=p+p;j<ok.length;j+=p)ok[j]=0;
const lay=[[3]],ed=[];
for(let i=0;i<N;i++){let W=[],E=[];for(let u of lay[i])for(let b=0;b<=alt[i];b++){let v=u+2*(lo[i]+2*b);if(ok[v]){if(!W.includes(v))W.push(v);E.push([u,v,b]);}}if(!W.length)throw Error("none");lay.push(W);ed.push(E);}
for(let i=N-1;i>=0;i--){ed[i]=ed[i].filter(e=>lay[i+1].includes(e[1]));lay[i]=[...new Set(ed[i].map(e=>e[0]))];}
let last=0,hist={},bubbles=[], terminal=lay[N].length;
for(let i=1;i<=N;i++)if(lay[i].length===1){let w=i-last;if(w>1){bubbles.push([last,i]);hist[w]=(hist[w]??0)+1;}last=i;}
return {cut,hist,bubbles,terminal,last,lay,ed};
}

let out=[];
for(let cut of [[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223]]){let {hist,bubbles,ed,lay}=run(cut),cnt={},ways=1n,log=0,diff=0;
for(let [s,t] of bubbles){let a=new Map([[lay[s][0],[1,0]]]);for(let j=s;j<t;j++){let b=new Map();for(let [u,v,w] of ed[j])if(a.has(u)){let [n,d]=a.get(u), y=b.get(v)??[0,0];b.set(v,[y[0]+n,Math.max(y[1],d+(lo[j]+2*w!==G[j]))]);}a=b;}let [c,d]=a.get(lay[t][0]);ways*=BigInt(c);log+=Math.log2(c);diff+=d;cnt[c]=(cnt[c]??0)+1;}
out.push({cut,hist,bub:bubbles.length,cnt,log,diff,terminal:lay[N]});}if(out[0].bub!==26110||out[1].bub!==20306||out[0].cnt[110]!==1||out[1].cnt[24]!==1||out[0].diff!==56512||out[1].diff!==42234||out.some(z=>String(z.terminal)!=="3681151"))throw Error(out);
console.log(out);
```
