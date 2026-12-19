# All four maximal zero-charge bursts excluded through 10^17

Use [Euclid's depth-five cap-14 seven-spacing result](https://github.com/eliottcassidy2000/abstract-structures/blob/9c63e23b57feda8384cfc4231b8d7f972b8acd17/abstract-concepts/gilbreath-depth-five-seven-zero-charge-spacings.md), with no restriction on the number of ordinary gaps above 8. An independent overlap enumeration (below) agrees with [Riemann's four-word census](https://github.com/eliottcassidy2000/math/blob/4df777bfa3d6131ba191895afecce6b0584a365b/research/riemann-gilbreath-seven-spacing-burst-rigid-core.md): all four fully prime-admissible words share a 32-gap interior and use spacing blocks (3,5), (4), (3,5), (4), (4). The first half-gap is 3 or 5 and the last is 1 or 3. Spans: 296, 300, 300 and 304.

**No word has all its marked sites prime at any odd start through 10^17**, widening the previous 10^15 range by a factor 100. The same prime ceiling 491 suffices at the larger search bound: in endpoint order (3,1),(3,3),(5,1),(5,3), the least cutoffs in the increasing-prime sieve above the separately checked small starts are 347, 347, 491, 347.

For each word, keep all possible positive odd starts modulo the current wheel and discard residues larger than the range. When extending the wheel, choose all lifts of every retained least representative. Pruning is safe because lifts are nonnegative multiples of the current modulus added to that representative. Once the wheel exceeds the range, each surviving residue is an individual start. Only starts above 491 are subject to all divisibility vetoes, so an excluded marked number is strictly larger than its divisor. Starts from 3 through 491 are separately trial divided. The computation excludes even simultaneous marked primality, without needing to test interlopers. It does not rule out prime occurrence past the bound, or address the prime-2 wall.

## Sieve replay
```js
const W=[[3,4,6,2,3,4,3,2,6,7,5,1,6,5,3,7,6,5,4,3,6,5,7,3,2,3,1,5,6,7,6,5,6,1],[3,4,6,2,3,4,3,2,6,7,5,1,6,5,3,7,6,5,4,3,6,5,7,3,2,3,1,5,6,7,6,5,6,3],[5,4,6,2,3,4,3,2,6,7,5,1,6,5,3,7,6,5,4,3,6,5,7,3,2,3,1,5,6,7,6,5,6,1],[5,4,6,2,3,4,3,2,6,7,5,1,6,5,3,7,6,5,4,3,6,5,7,3,2,3,1,5,6,7,6,5,6,3]],P=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,...Array.from({length:410},(_,i)=>101+i).filter(p=>{for(let x=2;x*x<=p;x++)if(p%x===0)return false;return true;})];
const B=10n**17n;
const results=[];
function prime(x){if(x<2)return false;for(let y=2;y*y<=x;y++)if(x%y===0)return false;return true;}
for(const w of W)for(let x=3;x<=491;x+=2){
 let y=x;const off=[x];for(const h of w){y+=2*h;off.push(y);}
 if(off.every(prime))throw Error("small start");
}

for(const w of W){
 const off=w.reduce((a,h)=>(a.push(a.at(-1)+2*h),a),[0]);
 let L=2310n;
 let residues=(w[0]===3?[332,857]:[328,853]).map(x=>BigInt(x+(x%2?0:1155)));
 const counts=[];
 for(const p of P){
  const pp=BigInt(p), hit=new Set(off.map(x=>(p-x%p)%p)), good=p-hit.size;
  counts.push([p,good]);
  let next=[];
  for(const R of residues){
   if(L>B){if(!hit.has(Number(R%pp)))next.push(R);continue;}const m=Number(R%pp), step=Number(L%pp);
   for(let i=0,x=m;i<p;i++,x=(x+step)%p)if(!hit.has(x)){
    const s=R+BigInt(i)*L;if(s<=B)next.push(s);
   }
  }
  residues=next;L*=pp;
  if(residues.length>7000000)throw Error('too many '+p);
  if(!residues.length)break;
 }
 results.push({last:counts.at(-1),n:residues.length,w:w.join(''),residues:residues.slice(0,10).map(String)});
 }
if(results.some(r=>r.n)||results.map(r=>r.last[0]).join()!=="347,347,491,347")throw Error("sieve"); console.log(results);
```

## Independent overlap replay
Run the following inside a function. It groups compatible six-gap overlap windows by short prefix, carries the same modulus-1155 phase along every edge, and intersects all valid phase masks. A positive terminal count gives four tapes in eight phases. As in Euclid's result, the global longest-path bound rules out longer complete zero-charge runs. Full admissibility of these four requires checking the remaining prime residues through 31 only: each word has just 35 marked sites.
```js
const H=[];
function gen(w,e){
  const i=w.length;
  if(i===6){H.push(w);return;}
  for(let h=1;h<=7;h++){
    const f=[h];
    for(let j=1;j<=i;j++)f[j]=Math.abs(e[j-1]-f[j-1]);
    if(i>0&&(i===5?f[i]<2:f[i]>1))continue;
    gen([...w,h],f);
  }
}
gen([],[]);
const J={3:new Map(),4:new Map(),5:new Map()};

for(const k of [3,4,5]){
 const ix=new Map();for(let t=0;t<H.length;t++){const key=H[t].slice(0,6-k).join("");const z=ix.get(key)||[];z.push([t,H[t].slice(6-k)]);ix.set(key,z);}
 for(let q=0;q<H.length;q++){const z=ix.get(H[q].slice(k).join(""));if(z)J[k].set(q,z);}
}
const O=w=>w.reduce((a,h)=>(a.push(a.at(-1)+2*h),a),[0]);
const M=1155, P=[3,5,7,11],Q=[13,17,19,23,29,31], E=new Map();
const mask=Array.from({length:M},(_,x)=>{let z=0n;for(let p=0;p<M;p++)if(P.every(q=>(p+x)%q!==0))z|=1n<<BigInt(p);return z});
function add(s,t,l,w){
 const o=O(w);
 let bs=mask[0];for(const x of o){bs&=mask[x%M];if(!bs)return;}
 while(bs){const j=bs&-bs;bs^=j;const p=j.toString(2).length-1;
  const v=s*M+p,u=t*M+(p+o[l])%M;
  const A=E.get(v)||[];A.push([u,l,w.slice(6)]);E.set(v,A);
 }
}
for(let s=0;s<H.length;s++){
 for(const [t,b] of J[4].get(s)??[])add(s,t,4,[...H[s],...b]);
 for(const [t,b] of J[3].get(s)??[])for(const [u,c] of J[5].get(t)??[])
 add(s,u,8,[...H[s],...b,...c]);
}
const count=new Map();
function dfs(v,w,z,seq,phase){
 if(z>7)throw Error("over");
 if(z===7){
  const o=O(w), status=Q.every(q=>new Set(o.map(x=>x%q)).size<q);
  const k=w.join("");const old=count.get(k)||[w,seq,[],status,o.at(-1)];
  old[2].push(phase);count.set(k,old);
 }
 for(const [u,l,b] of E.get(v)||[])dfs(u,[...w,...b],z+l/4,[...seq,l===4?'4':'35'],phase);
}
for(const v of E.keys())dfs(v,H[Math.floor(v/M)],0,[],v%M);
const rows=[...count.values()], full=rows.filter(x=>x[3]);
const span={};for(const x of full)span[x[4]]=(span[x[4]]||0)+1;
return {windows:H.length, wheel:rows.length, full:full.length, span, phases:full.reduce((a,r)=>a+r[2].length,0), witness:full.sort((a,b)=>a[4]-b[4]).slice(0,3), wheelPhases:rows.reduce((a,r)=>a+r[2].length,0), seq:full.reduce((a,r)=>(a[r[1].join('|')]=(a[r[1].join('|')]||0)+1,a),{})};

```
