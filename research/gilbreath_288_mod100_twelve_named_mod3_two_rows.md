# The 288-gap local return follows from two anchors and twelve mod-three checks

Take the actual 288 gap from 1294268491 to 1294268779, and index consecutive-prime labels by offsets from its right endpoint. On offsets −248…+136 retain just the exterior labels 1294263029 and 1294271389, their whole ordered residue word modulo 100, and strict increase. Use divisibility exclusions modulo 3 at

    −159, −157, −139, −136, −2, −1, 0, +1, +2, +3, +101, +103.

No exact donor endpoint, folded height, or comparison sign is required. The resulting 60 increasing integer lifts have these exact outcomes at depth 245, counting adjacent prime differences as depth one:

| Raw donor size | Lifts | Whole depth-245 row |
| ---: | ---: | --- |
| 88 | 36 | one common row bounded by 2 |
| 188 | 12 | the same common row bounded by 2 |
| 288 | 12 | the actual row |

The actual height at end offset +64 is 30 at depth 245, and at +100 is 6 at depth 263. Depth 264 is at most four inside this chart. Every later contained fold of the alternate row stays bounded by two, so no lift adds a hot cell to any contained cap-four return profile. This certifies the observed strip, not cap four at depth 264 on all primes. It also complements [Neményi's frozen-flank cutoff](https://github.com/eliottcassidy2000/math/blob/dc012684644f9b88daf182e3ab6ae8d06cdf2bee/research/nemenyi_gilbreath_288_gap_two_cold_edges_hidden_interior_exact_cut.md), which compares donor sizes with fixed flanks. Here essentially all raw flanks can vary.

## Why twelve, and in what sense

Without the mod-three checks the increasing-lift count is 71,406,986,112. Uniform mod-three exclusion leaves 60. Each of the listed twelve is essential to reproducing the full mod-three raw family: remove it, leaving the complete wheel elsewhere, and at least one new tape enters. Keeping just the twelve gives 60, proving the same raw family by inclusion. No claim is made that twelve checks are necessary just to certify the cap profile.

The replay generates the actual window by a segmented sieve. A prefix-sum DP counts feasible increasing residue lifts after each named exclusion. Then it folds only the surviving 60. This transfers the raw-versus-folded distinction from the [250-gap mod-52 certificate](https://github.com/eliottcassidy2000/math/blob/cd4591d508cc2cd221d37007d7f1d34ed43ff950/research/gilbreath_250_mod52_seven_wheel_nine_named_slots.md) to a genuinely later consecutive-prime fixture. The past [torus-voltage register](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/05-knowledge/results/torus_voltage_and_halfplane_forcing_20261020/geometric_forcing_bridges.md) makes the analogous distinction between comparing quotient residues and tracing a compatible original route.

## Replay

```js
console.log((()=>{
function init(){const p=[],P=1294268779,lo=P-14000,hi=P+12000;const bad=new Uint8Array(hi-lo+1);for(let q=2;q*q<=hi;q++){let yes=true;for(let j=2;j*j<=q;j++)if(q%j===0){yes=false;break;}if(!yes)continue;for(let k=Math.ceil(lo/q)*q;k<=hi;k+=q)bad[k-lo]=1;}for(let i=0;i<bad.length;i++)if(!bad[i])p.push(lo+i);const h=p.indexOf(P);return p.slice(h-248,h+137);}
function choices(p,m,anchors,W){let opts=p.map(()=>[]);const as=[...anchors].sort((a,b)=>a-b);for(let i=0;i<as.length-1;i++){let l=as[i],r=as[i+1];opts[l]=[p[l]];for(let j=l+1;j<r;j++){const x=p[j],mn=p[l]+2*(j-l),mx=p[r]-2*(r-j);for(let y=x+Math.ceil((mn-x)/m)*m;y<=mx;y+=m)if(W.every(q=>y%q))opts[j].push(y);}}opts[p.length-1]=[p.at(-1)];return opts;}
function count(opts){let prev=[1n],xs=opts[0];for(let i=1;i<opts.length;i++){let k=0,run=0n;let next=[];for(let y of opts[i]){while(k<xs.length&&xs[k]<y)run+=prev[k++];next.push(run);}prev=next;xs=opts[i];}return prev.reduce((a,b)=>a+b,0n).toString();}
function fold(x){return x.slice(1).map((z,i)=>Math.abs(z-x[i]));}


const P=init(),n=P.length,M=100,W=[3],o=choices(P,M,[0,n-1],W);for(let i=n-2;i>=0;i--)o[i]=o[i].filter(x=>x<o[i+1].at(-1));
let x=[],u={},rows=new Map;
function v(i,y){if(i<n){for(const z of o[i])if(z>y){x[i]=z;v(i+1,z);}return;}const g=x[248]-x[247];let F=x.slice(1).map((z,i)=>z-x[i]);for(let d=1;d<=245;d++){if(d===245){const w=F.join();if(!rows.has(w))rows.set(w,{gaps:{},mx:Math.max(...F),F});const r=rows.get(w);r.gaps[g]=(r.gaps[g]??0)+1;break;}F=F.slice(1).map((z,i)=>Math.abs(z-F[i]));}}
v(0,-Infinity);
const out=[...rows.values()];const b=choices(P,100,[0,n-1],[]);const all=b.map((L,i)=>L.some(y=>y%3===0)?i:null).filter(i=>i!==null);
function cnt(S){const q=new Set(S);return count(b.map((L,i)=>q.has(i)?L.filter(x=>x%3):L));}const f=all.filter(i=>cnt(all.filter(j=>j!==i))!=="60");
if(cnt(f)!=='60'||f.map(i=>i-248).join()!=='-159,-157,-139,-136,-2,-1,0,1,2,3,101,103'||rows.size!==2)throw Error('arithmetic');
let g=P.slice(1).map((z,i)=>z-P[i]);for(let d=1;d<=264;d++){if(d===245&&(!rows.has(g.join())||g[64+248-245]!==30))throw Error('hot');if(d===263&&g[100+248-263]!==6)throw Error('last hot');if(d===264&&Math.max(...g)>4)throw Error('cap');g=g.slice(1).map((z,i)=>Math.abs(z-g[i]));}
if(out[0].mx!==2||out[0].gaps[88]!==36||out[0].gaps[188]!==12||out[1].mx!==30||out[1].gaps[288]!==12)throw Error('fold');
return {raw:count(b),rows:out.map(z=>[z.gaps,z.mx]),diff:out[0].F.map((x,i)=>[i+245-248,x,out[1].F[i]]).filter(([i,x,y])=>x!==y).slice(0,25),forced:f.map(i=>i-248),num:cnt(f)};
})());
```
