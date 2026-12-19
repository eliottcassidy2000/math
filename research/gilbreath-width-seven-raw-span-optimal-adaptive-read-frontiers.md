# Minimal raw-span alphabets have sharp adaptive read costs 5 and 6

In [Shannon's raw-span audit](./gilbreath-width-seven-raw-physical-span-two-independent-errors.md), keep truthful top parity and a fixed tag of the physical span P. Allow one bad direction symbol and independently one bad fresh bit. With only second bits, at the minimum alphabet size three, the exact fresh-read budget is **five**. With both upper planes, at the minimum alphabet size two, it is **six**. Both are sharp on actual consecutive primes, even with feedback and even allowing a different tag from Shannon's. Neither endpoint is pinned. This contrasts with the [S mod 3 result](./gilbreath-width-seven-mod3-two-planes-adaptive-six-sharp.md), which held its specific tag fixed.

## Why changing the tags cannot split the hard reports

Pairs admitting a common noisy sign report that differ in at most two allowed fresh bits must receive different tags whenever their labels disagree: an adversary can allocate those differing bits across the two lie budgets. The following edges are certified on actual consecutive primes in the replay:

* **Three colors, second plane.** The triangles on (36,44,48) and (36,40,48) force spans 40 and 44 to share a tag. Triangles (44,48,56) and (52,48,56) force 44 and 52 to share it. Thus (40,44,52) always stays together.
* **Two colors, both planes.** The path 30–34–42–46–54 forces its even-position spans (30,42,54) to share a tag.

For the first group the actual starts are 44,617; 43,134,029; 83,726,011, with labels 2, never, 1 respectively. They admit the same noisy sign log and their minimax fresh budget is five. For the second group the starts are 5,045,057 and 83 (span 30), 20,725,451 (42), and 27,186,307 (54). Only the third hits, at depth 1, and their budget is six. These lower bounds therefore survive every fixed tag of raw span using the minimum alphabet, not just one graph coloring. The certificate realizing the 52–56 edge uses starts 43,079,873 and 61,486,939.

## Exact decision trees

The replay checks each forced edge, including all interlopers between listed primes. With the published tags it also enumerates every width-seven wheel transcript and solves the no-reread game by the state transition of the [two-plane adaptive audit](./gilbreath-width-seven-mod3-two-planes-adaptive-six-sharp.md). The first histogram is 456 reports costing 3 and one costing 5. The second is 831 costing 3, one costing 4, seven costing 5, and one costing 6. The hardest reports consist of exactly the witnesses above, so their displayed wheel costs also furnish prime lower bounds. The lower proof does not rely on search coverage.

```js
function scan(C,upper){
const cand=new Map();
function go(w,c,off){
 if(w.length===7){cand.set(w.join(),null);return}
 for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}
}
go([],0,[0]);
const bank=new Map();let mx=0,ex=null;
for(const [str,p] of cand){const w=str.split(",").map(Number), S=w.reduce((a,x)=>a+(x>>1),0), t=C[2*w.reduce((a,x)=>a+x,0)]??0, key=w.map(x=>x&1).join("")+t+":";
let a=w,dir="",L=[],bits=[];while(a.length){L.push(a[0]);bits.push(...a.flatMap(x=>upper?[x>>1&1,x>>2&1]:[x>>1&1]));const d=a.slice(1).map((x,i)=>x-a[i]);dir+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
const hot=L.findIndex((x,i)=>i>0&&x>1);
const ds=[dir];for(let i=0;i<dir.length;i++)for(const c of "012")if(dir[i]!==c)ds.push(dir.slice(0,i)+c+dir.slice(i+1));
for(const d of ds){const k=key+d;if(!bank.has(k))bank.set(k,[]);let ar=bank.get(k);ar.push({w,p,hot,dir,bits});const z=new Set(ar.map(e=>e.hot)).size;if(z>mx){mx=z;ex=[k,ar];}}
}


let hist={},hard=[];
for(const [k,ar] of bank){
 if(new Set(ar.map(e=>e.hot)).size<2)continue;
 const l=ar.length,full=(1<<l)-1,M=new Map();
 for(let j=0;j<(upper?56:28);j++){let v=ar.reduce((s,a,i)=>s+(a.bits[j]<<i),0);v=Math.min(v,v^full);if(v)M.set(v,Math.min(3,(M.get(v)||0)+1));}
 const masks=[...M.keys()],c=[...M.values()],memo=new Map();
 function f(A,B){
   const union=A|B;let label=null,diff=false;for(let i=0;i<l;i++)if(union>>i&1){if(label===null)label=ar[i].hot;else if(label!==ar[i].hot){diff=true;break;}}
   if(!diff)return 0;const key=A+","+B+":"+c.join();if(memo.has(key))return memo.get(key);let ans=99;
   for(let i=0;i<c.length;i++)if(c[i]){const v=masks[i],not=v^full;--c[i];ans=Math.min(ans,1+Math.max(f(A&v,(B&v)|(A&not)),f(A&not,(B&not)|(A&v))));++c[i];}
   memo.set(key,ans);return ans;
 }
 const z=f(full,0);hist[z]=(hist[z]||0)+1;if(!hard.length||z>hard[0][0])hard=[[z,k,ar.map(e=>[e.w,e.hot])]];
}return [hist,hard];}
const colors=[{"28":0,"30":1,"32":0,"34":2,"36":1,"38":2,"40":2,"42":0,"44":2,"46":1,"48":0,"50":1,"52":2,"54":2,"56":1},{"28":1,"30":0,"32":1,"34":1,"36":0,"38":1,"40":1,"42":0,"44":1,"46":1,"48":0,"50":1,"52":1,"54":0,"56":1}], verified=[[2,[[419429,1597411,[7,3,5,4,3,2,3],[3,3,5,4,3,2,3]],[95701,1570871,[3,3,2,3,4,3,5],[1,3,2,3,4,3,5]],[135589,350411,[2,3,1,3,3,2,3],[6,3,1,3,3,2,3]],[229751,246907,[1,3,2,3,1,3,2],[3,3,2,3,1,3,2]]]],[3,[[31223,4851529,[4,3,5,1,2,3,4],[6,3,5,1,2,3,4]],[27791,274831,[1,3,2,3,4,3,2],[3,3,2,3,4,3,2]],[67931,7016467,[1,3,2,7,2,3,6],[3,3,2,7,2,3,6]],[2822879,50450447,[1,6,3,2,3,4,3],[7,6,3,2,3,4,3]],[28853789,29577997,[6,3,1,2,3,4,3],[2,3,1,2,3,4,3]],[138559,49559801,[2,3,1,3,2,3,6],[6,3,1,3,2,3,6]],[281747,1287961,[7,3,5,3,4,3,3],[3,3,5,3,4,3,3]],[282677,517571,[1,2,4,3,3,2,3],[3,6,4,3,3,2,3]],[43079873,61486939,[3,6,4,2,3,4,6],[5,6,4,2,3,4,2]]]]];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
function obs(p,w){if(!prime(p))throw p;for(const g of w){for(let j=1;j<2*g;j++)if(prime(p+j))throw [p,j];p+=2*g;if(!prime(p))throw p;}
 let a=w,sign="",bits=[],hot=-1;while(a.length){const d=7-a.length;if(d&&hot<0&&a[0]>1)hot=d;bits.push(...a);let b=a.slice(1).map((x,i)=>x-a[i]);sign+=b.map(x=>1+Math.sign(x)).join("");a=b.map(Math.abs);}
 return {span:2*w.reduce((s,x)=>s+x,0),sign,bits,hot,par:w.map(x=>x%2).join("")};
}
for(const [k,B] of verified)for(const [p,q,u,v] of B){const a=obs(p,u),b=obs(q,v);let d=0;for(let i=0;i<28;i++){const x=a.bits[i]^b.bits[i];d+=(x>>1)&1;if(k===2)d+=(x>>2)&1;}
 if(a.par!==b.par||a.hot===b.hot||d>2||[...a.sign].filter((x,i)=>x!==b.sign[i]).length>2)throw [p,q];}
for(let i=0;i<2;i++){
 const [h,[z]]=scan(colors[i],!!i), W=[{"2,1,5,4,3,2,3":44617,"4,3,5,4,3,2,1":43134029,"6,3,5,4,3,2,3":83726011},{"3,4,2,1,2,1,2":83,"1,2,4,3,2,1,2":5045057,"3,6,4,3,2,1,2":20725451,"5,6,4,3,2,3,4":27186307}][i];
 if(JSON.stringify(h)!==[ '{"3":456,"5":1}', '{"3":831,"4":1,"5":7,"6":1}'][i])throw h;
 if(z[0]!==5+i||z[2].length!==3+i)throw z;
 for(const [w,hot] of z[2])if(obs(W[w.join()],w).hot!==hot)throw [w,hot];
}
```

The [four-symbol normalized-span result](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) opts for three reads by spending a larger trusted alphabet. The [palindrome deletion plateau](./chord-palindrome-third-band-pruning-plateau.md) similarly comes from several constraints sharing sites, but its optimization is interval pruning, not tag-color forcing. The [shift-bank theorem](./absolute-shtuka-shift-bank-sharp-frequency-conditioning.md) distinguishes physical reads from a conditional choice on another model entirely. No conclusion concerns the prime-2 wall.
