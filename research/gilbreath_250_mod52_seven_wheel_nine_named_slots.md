# Nine named mod-seven checks replace the 250-gap mod-five wheel

Keep the [241 labels in the original mod-52 chart](https://github.com/eliottcassidy2000/math/blob/a12858e700d0e89689fb594b7cf0c5b97e75128c/research/nemenyi_gilbreath_250_guard_mod52_two_endpoint_two_folded_strips.md), exterior anchors 387095953 and 387100933, and no multiples of 3. Index offsets from 387096383, the right end of the actual 250 gap. Drop **all** mod-five checks. Checking mod 7 only at

    −5, −3, −1, 0, +3, +6, +7, +144, +145

gives exactly the same **3,392** increasing integer lifts as imposing a full mod-seven wheel. Of those, 64 give the actual depth-229 row and 3,328 give the same cap-two row as the mod-five chart. Thus both optimal cap-four returns (12 cells from 229, 11 from 230) are unchanged, including the full optimal-profile families; subsequent rows are deterministic. That conclusion holds inside the chart, not globally.

## Exact arithmetic certificate

Build for each slot its ordered list of candidate integers using the two anchor bounds, the mod-52 residue, and exclusion of multiples of 3. For any named mod-seven set, delete divisible entries at those slots. For each integer y in a new slot, the number of prefixes ending there is the prefix sum of earlier counts at x<y. This counts without knowing any folds. The full wheel is a subset of the named wheel and the counts are equal, proving equality of raw fibers. Omitting each of the nine named checks even while imposing all mod-seven checks at other slots increases the raw count. Therefore these nine form the unique minimum bank for the exact raw family among mod-seven exclusions. Raw-family minimality does not assert smallest guard or folded-row cost. Then enumerate and fold the 3,392 accepted lifts, reusing Neményi's chart rather than treating all synthetic alternatives as prime.

An older [July two-anchor CRT certificate](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/05-knowledge/results/lrc_two_anchor_hereditary_crt_wheel_codex_20260721.out) keeps prime-labelled annihilators; here there are explicit prime-labelled slots. The [staircase tournament independence polynomial](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/05-knowledge/results/markov_staircase_h.out) motivates counting a combinatorial layer before evaluating its observable; equal raw and folded counts are distinct tests. The [lattice-links audit](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/05-knowledge/results/lattice_bridges_audit_20261021.md) motivates retaining the original frame; changing exterior anchors can change the accounting.

## Standalone replay

```js
function init(){let p=[];for(let x=387095001;x<=387101001;x+=2){let q=3;for(;q*q<=x&&x%q;q+=2){}if(q*q>x)p.push(x);}const a=p.indexOf(387096079),b=p.indexOf(387100793); if(b-a!==230)throw Error("depth");return p.slice(a-5,b+6);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}

const P=init(),n=P.length,b=choices(P,52,[0,n-1],[3]);
const S=[-5,-3,-1,0,3,6,7,144,145].map(i=>i+11);
const filter=K=>{const Q=new Set(K);return b.map((L,i)=>Q.has(i)?L.filter(y=>y%7):L);};
const U=b.map((L,i)=>L.some(y=>y%7===0)?i:null).filter(i=>i!==null);
if(count(filter(U))!=="3392"||count(filter(S))!=="3392")throw Error("fiber");
for(const k of S)if(count(filter(U.filter(i=>i!==k)))==="3392")throw Error("necessity");
const o=filter(S),x=new Int32Array(n),f=new Int32Array(n-1),H={};
for(let i=n-2;i>=0;i--)o[i]=o[i].filter(x=>x<o[i+1].at(-1));
function visit(i,last){
 if(i<n){for(const y of o[i])if(y>last){x[i]=y;visit(i+1,y);}return;}
 for(let i=0;i<n-1;i++)f[i]=x[i+1]-x[i];
 for(let j=1;j<229;j++)for(let i=0;i<n-j-1;i++)f[i]=Math.abs(f[i+1]-f[i]);
 const k=f.slice(0,12).join();H[k]=(H[k]??0)+1;
}
visit(0,-Infinity);
if(Object.keys(H).length!==2||H["0,0,4,2,2,0,10,0,2,2,6,0"]!==64||H["0,0,0,2,2,0,2,0,2,2,2,0"]!==3328)throw Error("folds");
console.log(H);
```
