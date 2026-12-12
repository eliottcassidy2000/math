# Gap-14 Gilbreath cones reach the binary alphabet by depth 217

For consecutive odd primes with ordinary gaps at most 14, the unsigned half-gap apex lies in \(\{0,1\}\) by depth 217. This is a rigorous local upper bound, not a sharp cutoff or a claim about gaps larger than 14. In fact every such target cone contains an odd entry in its depth-83 row.

## From an unsigned cone to a synchronized pair

Let \(x_i=(p_i-1)/2\) and write the half-gaps \(g_i=x_{i+1}-x_i\). Write \(D\) for unsigned adjacent difference and \(S\) for the forward shift. The [ternary cutoff](https://github.com/eliottcassidy2000/math/commit/bffc418a6286735fae73fb61c67bb051b70d2a9f) bounds the depth-83 row by 2. If a later apex is 2, maximum rigidity forces the full depth-83 ancestor strip to be \(\{0,2\}\)-valued. In particular it is even.

Absolute differences reduce to the operator \(1+S\) over \(\mathbb F_2\). Hence the all-even depth-83 row would give \((1+S)^{84}x=0\) wherever that read fits. Apply another 44 difference steps. In characteristic two \((1+S)^{128}=1+S^{128}\), so \(x_i\equiv x_{i+128}\pmod 2\) throughout the remaining comparison window.

At depth 217 there are 218 half-gaps. Split the point sequence at point 128. The first 128-edge path must reach its marked join, and its first 90 steps must match the parity of the first 90 steps from the join onward. This means equality of the absolute point parities at the initial pair and after each of the 90 coordinated moves. The test relaxes the full depth-83 parity equation to these synchronized reads.

## Finite Boolean comparison and CRT refinement

On the wheel through 23, draw a forward edge for every legal half-gap from 1 to 7. A wheel hole longer than 7 gives a cut in each period, so all paths lie in finite ordered components. For each possible point-128 join, compute which vertices can reach it in exactly \(k\) moves for \(0\le k\le128\). Then run the two-walk matrix on pairs of equal-parity vertices, keeping only first-lane positions that can still reach the join at time 128. In Boolean matrix terms this is the direct-product transition restricted to the diagonal parity pairs. The second lane must have room for the remaining steps. This checks all placements of the marked split, without enumerating complete raw words.

To add a prime \(q\), delete one congruence class from each component surviving the comparison and split at any new holes. All \(q\) deletions are possible lifts because \(q\) is coprime to the previous wheel; any actual prime window above the sieve primes must use one of them. Translating to the first component point preserves equality of point parities, so identical translated component shapes can be deduplicated. Discarding infeasible components early is exact because deleting sites cannot introduce a new permitted path. The surviving-shape counts are 122, 118, 120, 54, 24, 12, 8, 4, and 0 after primes 23, 29, 31, 37, 41, 43, 47, 53 and 59 respectively, ending at zero. Thus every valid target cone has a nonzero parity read at depth 83, and none has apex 2. No block starting at an odd prime through 59 meets the cap at this length, as checked directly, and binary closure gives all later depths.

This is not a length-only exclusion: the following residue-admissible word has 252 gaps and ordinary span 1,790. Its selected sites miss a class at every prime. It is not asserted to occur as an actual consecutive-prime block.

    336316632315361542721273533133351545162123456435372732631362751653343537242762454234515132127632721233645435453331626721573632364335754531243623424561234512675721237651632732165121231564324542312751234323372615121515643215345165312316324323156312315643

## Exact replay

```js
function comp(P,cap,min){
 const W=P.reduce((x,y)=>x*y,1),U=new Uint8Array(W).fill(1);
 for(const p of P)for(let x=(p-1)/2;x<W;x+=p)U[x]=0;
 let s=-1,z=-1;for(let x=0;x<W;x++)if(U[x]){if(z>=0&&x-z>cap){s=x;break;}z=x;}
 if(s<0)throw Error("uncut");
 const a=[];let w=[],top=0;function save(){top=Math.max(top,w.length);if(w.length>=min)a.push(w);w=[];}
 for(let t=s;t<s+W;t++)if(U[t%W]){if(w.length&&t-w.at(-1)>cap)save();w.push(t);}
 save();return {W,comps:a,top};
}

const C=7,L=128,P=[3,5,7,11,13,17,19,23];
function match(v,H){
 const n=v.length,adj=v.map((x,i)=>{const a=[];for(let j=i+1;j<n&&v[j]-x<=C;j++)a.push(j);return a;});
 const A=Array.from({length:L+1},()=>new Uint8Array(n)),seen=new Int32Array(n*n);let epoch=0;
 for(let s=L;s+H<n;s++){
  for(const a of A)a.fill(0);A[0][s]=1;
  for(let k=1;k<=L;k++)for(let i=s-k;i>=0;i--)if(adj[i].some(j=>A[k-1][j]))A[k][i]=1;
  let a=[];for(let i=0;i+L<=s;i++)if(!((v[i]^v[s])&1)&&A[L][i])a.push(i*n+s);
  for(let t=0;t<H&&a.length;t++){
   const b=[];epoch++;
   for(const k of a){const i=k/n|0,j=k%n;
    for(const u of adj[i])if(A[L-1-t][u])for(const w of adj[j])if(w+H-1-t<n&&!((v[u]^v[w])&1)){
     const z=u*n+w;if(seen[z]!==epoch){seen[z]=epoch;b.push(z);}
    }
   }a=b;
  }
  if(a.length)return true;
 }
 return false;
}
function refine(H,Q){
 const m=L+1+H,{comps}=comp(P,C,m);let active=new Map();
 function insert(v){const a=v[0];v=v.map(x=>x-a);const k=v.join(",");if(!active.has(k)&&match(v,H))active.set(k,v);}
 for(const v of comps)insert(v);const counts=[active.size];
 for(const p of Q){
  if(!active.size){counts.push(0);continue;}
  const now=active;active=new Map();const checked=new Set();
  for(const v of now.values())for(let r=0;r<p;r++){
   let a=[];
   function flush(){if(a.length>=m){const k=a.map(x=>x-a[0]).join(",");if(!checked.has(k)){checked.add(k);insert(a);}}a=[];}
   for(const x of v)if(x%p!==r){if(a.length&&x-a.at(-1)>C)flush();a.push(x);}
   flush();
  }
  counts.push(active.size);
 }
 return counts;
}

const H=90,D=L+H-1,Q=[29,31,37,41,43,47,53,59],want=[122,118,120,54,24,12,8,4,0];
const seen=refine(H,Q);
if(JSON.stringify(seen)!==JSON.stringify(want))throw Error("component census "+JSON.stringify(seen));
const ps=[];for(let p=2;p<=5000;p++)if(ps.every(q=>p%q))ps.push(p);
for(let i=1;ps[i]<=Q.at(-1);i++){
 const a=ps.slice(i+1,i+D+2).map((p,j)=>(p-ps[i+j])/2);
 if(a.length!==D+1)throw Error("small-prime sample too short");
 if(Math.max(...a)<=7)throw Error("small capped block");
}
const w="336316632315361542721273533133351545162123456435372732631362751653343537242762454234515132127632721233645435453331626721573632364335754531243623424561234512675721237651632732165121231564324542312751234323372615121515643215345165312316324323156312315643",x=[0];for(const g of w)x.push(x.at(-1)+2*Number(g));
if(w.length!==252||x.at(-1)!==1790||ps.some(p=>p<=x.length&&new Set(x.map(y=>y%p)).size===p))throw Error("admissible long control");
console.log({depth:D,counts:seen,controlGaps:w.length});
```
