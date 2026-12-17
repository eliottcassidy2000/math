# Width-ten Gilbreath trigrams: one named gap, and two different fault budgets

**Scope:** positive integral half-gap words of length ten, with their first and last three entries and directed trigram multiset given. An admissible word has a possible start modulo every odd prime (starts for competing words can differ). The lower bounds below hold even when their starts have to agree modulo every prime. This is a sieve model, not an assertion that its witnesses occur as consecutive prime gaps.

Write the failure depth for the first row whose leading absolute difference is not 1, counting the half-gap row as depth zero, with “no failure by the end” allowed. The only admissible prefix that leaves depth uncertain after the first three entries is (1,2,4): the alternatives (1,2,2), (1,2,3), (1,2,5) fail by depth two except (1,2,2), which covers mod 3 in its first three steps; in fact the equation | |c−2|−1 |=1 permits only c=2 or 4 when the first two entries are 1,2. The other possibility for the second entry, 0, is excluded by positivity. This extends [the sharp width and span analysis](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md). The useful conceptual parallel is [addressed fold audits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md): deciding the boundary can discard more information than reconstructing its input.

| Target (on the live prefix) | Clean | One flagged erasure, fixed | One flagged erasure, adaptive | One wrong value (fixed or adaptive) |
|---|---:|---:|---:|---:|
| Entire word | 1 (gap 7) | 4 | 2 | Impossible even with all four reads |
| Failure depth | 1 (any hidden gap) | 2 | 2 | 3 |

## Finite reduction with no height cap

The trigram inventory and pinned ends give the middle multiset: the inventory of first letters of trigrams covers positions 1–8, and the last two positions are known. Canonicalize equality labels in the first word, assigning 0,1,2 to 1,2,4. Enumerate restricted-growth strings and permute four middle entries to get all possible second words. The independent-start mod 3 and mod 5 screens leave 78 ordered pairs from 1,884 (182 after mod 3); the first canonical words in these 78 pairs are all distinct. Each concrete first word thus has at most one mate. Each pair differs at position 7; the exact masks in positions 4–7 are among 9,10,12,14,15 with position 4 the low bit.

For differing failure depths, orient the pair to put the later failure first. It must be safe through the first differing position j; until then its leading rows coincide with the mate. Given the safe prefix before j, let R be its right edge from top to bottom. Appending x greater than 1+sum(R) makes every fold simple subtraction and leaves final value greater than 1. This gives an exhaustive finite list of literal safe prefixes through j. Assign the entries to their equality classes, then try all residues of unassigned classes separately at 3,5,7,11,13,17,19. Each local feasibility test is necessary, not a claim about prime realization. Only mask 15 survives, even allowing different starts. Exactly five ordered equality patterns survive this necessary test.

Full word: if position 7 is erased, identify the only possible mate and choose another disagreement. The common-start masks 9,10,12 force a fixed erasure bank to use all four positions, since each differs at position 7 and exactly one other. A distance-two pair cannot correct one bad value even if all four positions are read. Depth alone: a pair with differing answers disagrees at every hidden gap; two reads tolerate an erasure, and three tolerate one bad value. The common-start depth-3 versus depth-4 pair in the replay makes these lower bounds sharp, including adaptive two reads with one possibly wrong: an adversary can give one answer from each candidate, leaving either candidate feasible. Common admissibility for witnesses beyond 19 is automatic (at most 22 occupied offsets; mod 2 automatic, and multiplication by 2 is invertible at every odd prime).

## Exact replay

```js
function scan(W){
const A=[0,1,2];function g(a){return a.slice(2).map((v,i)=>a.slice(i,i+3).join(":")).sort().join(",");}
const o=[];
function fill(max){
 if(A.length<W){for(let i=0;i<=max+1;i++){A.push(i);fill(Math.max(max,i));A.pop();}return;}
 const a=A.slice(),b=a.slice(),M=a.slice(3,-3),G=g(a);function perm(i){
  if(i===M.length){if(a.join()!==b.join()&&g(b)===G)o.push([a,b.slice(),max]);return;}
  let used=new Set;for(let j=i;j<M.length;j++)if(!used.has(M[j])){used.add(M[j]);[M[i],M[j]]=[M[j],M[i]];b[3+i]=M[i];perm(i+1);[M[i],M[j]]=[M[j],M[i]];}
 }perm(0);
}fill(2);return o;}
function admiss(a,b,k,p){const r=[1%p,2%p,4%p], out=[];function ok(w){let z=0,M=1;for(let i of w){z=(z+2*r[i])%p;M|=1<<z;}return M!==(1<<p)-1;}
 function walk(){if(r.length>k){if(ok(a)&&ok(b))out.push(r.slice());return;}for(let j=0;j<p;j++){r.push(j);walk();r.pop();}}walk();return out;}

const all=scan(10), p3=all.filter(a=>admiss(...a,3).length), P=p3.filter(a=>admiss(...a,5).length);
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
const mask=(a,b)=>a.slice(3,7).reduce((s,x,i)=>s+(x!==b[i+3]?2**i:0),0);
eq([all.length,p3.length,P.length,new Set(P.map(([a])=>a.join())).size],[1884,182,78,78]);
eq([...new Set(P.map(([a,b])=>mask(a,b)))].sort((a,b)=>a-b),[9,10,12,14,15]);
function sieveDepth(COMMON){function pref(n){let a=[[1,2,4]];function nxt(w){let d=w.slice(),R=[];for(let l=d.length;l>0;l--){R.push(d[l-1]);for(let j=0;j<l-1;j++)d[j]=Math.abs(d[j+1]-d[j]);}const out=[];for(let x=1;x<=1+R.reduce((s,d)=>s+d,0);x++){let z=x;for(const d of R)z=Math.abs(z-d);if(z===1)out.push([...w,x]);}return out;}while(a[0].length<n)a=a.flatMap(nxt);return a;}
function admit(a,b,k,p,V,shared){const W=V.map(v=>v===null?null:v%p);
 const mask=w=>{let x=0,h=1;for(const i of w){x=(x+W[i])%p;h|=1<<x;}return h;};
 const top=(1<<p)-1;
 function g(i){if(i>k){const x=mask(a),y=mask(b);return shared?(x|y)!==top:x!==top&&y!==top;}
 if(W[i]!==null)return g(i+1);
 for(let z=0;z<p;z++){W[i]=z;if(g(i+1)){W[i]=null;return true;}}W[i]=null;return false;
 }return g(0);}
const keep={};
for(const [a,b,k] of P){
 const j=a.findIndex((x,i)=>x!==b[i]),m=a.reduce((z,v,i)=>i>=3&&i<=6&&v!==b[i]?z+2**(i-3):z,0);
 let n=0,ex=[];
 for(const q of pref(j+1)){
  const V=Array(k+1).fill(null),seen=new Map;let ok=true;
  for(let i=0;i<=j;i++){let x=q[i],t=a[i];if(V[t]!==null&&V[t]!==x||seen.has(x)&&seen.get(x)!==t){ok=false;break;}V[t]=x;seen.set(x,t);}
  if(ok&&[3,5,7,11,13,17,19].every(p=>admit(a,b,k,p,V,COMMON))){n++;if(ex.length<2)ex.push(V);}
 }
 if(n)(keep[m]??=[]).push([a.join(""),b.join(""),j,n,ex]);
}
return keep;}
for(const mode of [false,true])eq(Object.entries(sieveDepth(mode)).map(([k,v])=>[k,v.length]),[["15",5]]);
const record=a=>[a.slice(0,3),a.slice(-3),a.slice(2).map((_,i)=>a.slice(i,i+3).join(":")).sort()];
function depth(a){let j=0;while(a.length&&a[0]===1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));j++;}return j;}
const cases=[["9",[51,[1,2,4,3,2,4,24,2,4,5],[1,2,4,24,2,4,3,2,4,5],3,3]],["10",[42,[1,2,4,5,4,5,10,5,4,2],[1,2,4,5,10,5,4,5,4,2],3,3]],["12",[36,[1,2,4,3,3,3,9,3,3,5],[1,2,4,3,3,9,3,3,3,5],3,3]],["15",[88,[1,2,4,33,2,4,6,33,2,1],[1,2,4,6,33,2,4,33,2,1],3,4]]];
for(const [m,[span,a,b,d,e]] of cases){
 eq(mask(a,b),+m);eq(record(a),record(b));eq([depth(a),depth(b)],[d,e]); eq(a.reduce((s,x)=>s+x,0),span);
 for(const p of [3,5,7,11,13,17,19]){
  const S=new Set([0]); for(const w of [a,b]){let t=0;for(const x of w){t=(t+x)%p;S.add(t);}}
  if(S.size>=p)throw Error("common wheel");
 }
}
console.log("Pattern counts, first-safe tests, and all four sharpness witnesses verified.");

```

## Actual consecutive-prime scan

In each width 10 through 19, the complete consecutive-prime windows with initial half-gaps (1,2,4) numbered 5,321 through 100,000,000. No two distinct words shared both the ending triple and trigram multiset at any one width. Repeated copies of the same word do not count as ambiguity. This finite observation does not rule out future collisions and does not prove Gilbreath.

```js
function survey(limit,W){
 const C=new Uint32Array((limit>>>6)+1);for(let p=3;p*p<limit;p+=2)if(!(C[p>>>6]&(1<<(p>>>1))))for(let v=p*p;v<limit;v+=2*p)C[v>>>6]|=1<<(v>>>1);
 const G=[],P=[],M=Array.from({length:W+1},()=>new Map()),counts=Array(W+1).fill(0),same=Array(W+1).fill(0),hits=Array.from({length:W+1},()=>[]);
 function depth(a){a=a.slice();for(let d=0;d<a.length;d++){if(a[0]!==1)return d;for(let j=0;j<a.length-d-1;j++)a[j]=Math.abs(a[j+1]-a[j]);}return a.length;}
 function accept(n,L){
   const a=G.slice(-L);
   if(a[0]!==1||a[1]!==2||a[2]!==4)return;
   counts[L]++;
   let rows=[];for(let i=0;i+2<L;i++)rows.push(a[i]*262144+a[i+1]*512+a[i+2]);
   if(a.some(v=>v>=512))throw Error("key height "+a);
   rows.sort((a,b)=>a-b);const k=a.slice(-3).join(",")+";"+rows.join(","),w=a.join(","),d=depth(a),prev=M[L].get(k);
   if(prev){if(prev.w!==w){same[L]++;if(d!==prev.d&&hits[L].length<15)hits[L].push([prev.p,P[P.length-L-1],prev.w,w,prev.d,d,n]);}}else M[L].set(k,{w,d,p:P[P.length-L-1]});
 }
 for(let n=3,prev=0;n<limit;n+=2)if(!(C[n>>>6]&(1<<(n>>>1)))){
   if(prev){G.push((n-prev)/2);if(G.length>W)G.shift();}
   P.push(n);if(P.length>W+1)P.shift();
   for(let L=10;L<=W&&L<=G.length;L++)if(G[G.length-L]===1)accept(n,L);
   prev=n;
 }
 return {limit,W,counts,same,hits};
}
return survey(100000000,19);
```
