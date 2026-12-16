# Exact all-prime composite-cover prices of the two joined collars

Extend the [eight single-collar minima](https://github.com/eliottcassidy2000/math/blob/5f69bf30df4d97e7fab2940c9079fadedc51772c/research/gilbreath-composite-cover-global-optima-matching-reservoir.md) to the two marked joins that had only [finite-bank minima](https://github.com/eliottcassidy2000/math/blob/fe5c66bf3e926b213bfa0fcafd9e2a3b5cabc572/research/gilbreath-smallest-composite-cover-modulus-versus-prime-cutoff.md). As in those notes, only the holes inside the two marked collars are to be struck; the interval between them is not required to be prime-free. A=1212221 and B=1222121 give the post-initial-4 gaps in units of six.

| Marked carriers | Gap between starting sites | Exact smallest product of used primes |
|---|---:|---:|
| A then B | 228 | 304250263527210 = 41# |
| B then A | 192 | 3707948398815570 = (43#)·53/(11·17) |

The second answer is strictly smaller than the old cutoff-bank optimum 43#. Its certificate uses prime 53 but omits both 11 and 17. Thus minimizing the largest available prime and minimizing the total CRT modulus give genuinely different optimal supports even for the same two marked collars. These certificates force designated composite holes while protecting endpoint residues; they do not prove that the endpoints are prime.

## Search bound and verification

Use the proved all-prime reservoir and residual matching algorithm in the single-collar result. Each join has thirty unresolved holes after the fixed 2/3 phases. To speed up the larger instance, a search state counts the maximum still-available capacity of each unused prime. For an unprocessed prime allow its largest multi-hit phase, and for a processed untaken prime allow at most one of the final holes: any earlier multi-hit phase was separately branched on, and a phase with at most one residual hit cannot later gain hits. The largest capacities give a lower bound on how many new factors are needed. Multiply that many cheapest eligible unused primes, ignoring their actual capacities, to bound the product below. This only prunes; the final matching still checks the physical incidence exactly. The finite replay gives explicit prime-residue witnesses and checks every protected and omitted site.

```js


function exact(E,H,bound){
 const D=Math.max(...H.flatMap(h=>[...H,...E].map(z=>Math.abs(h-z)/2)));
 const P=[2,3]; for(let p=5;P.filter(q=>q>D&&q>=5).length<H.length;p+=2)if(!P.some(q=>p%q===0))P.push(p);
 const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const G=P.slice(2).map(p=>{let m=new Map;for(let i=0;i<H.length;i++){
  let r=H[i]%p;if(!E.some(e=>e%p===r))m.set(r,(m.get(r)||0)|(1<<i));}
  const o=[...m.values()];return {p,any:o.reduce((a,b)=>a|b,0),multi:o.filter(x=>pc(x)>1)};});
 const M=G.map((g,i)=>i).filter(i=>G[i].multi.length).sort((i,j)=>Math.max(...G[j].multi.map(pc))-Math.max(...G[i].multi.map(pc))||i-j), used=G.map(()=>false), chosen=[];
 let best=BigInt(bound)+1n,witness=null,nodes=0;
 function finish(left,c){
  if(!left){best=c;witness=[...chosen];return;}
  const match=H.map(()=>-1);let k=pc(left),seen=0;
  function aug(i){
   let o=G[i].any&left&~seen;while(o){const b=o&-o;o^=b;if(seen&b)continue;
    seen|=b;let h=31-Math.clz32(b);
    if(match[h]<0||aug(match[h])){match[h]=i;return true;}}
   return false;}
  for(let i=0;i<G.length;i++)if(!used[i]&&(G[i].any&left)){
   const p=G[i].p;if(best!==null&&c*BigInt(p)>=best)return;
   seen=0;if(aug(i)){c*=BigInt(p);if(!--k){
     best=c;witness=[...chosen,...match.flatMap((j,h)=>j<0?[]:[[G[j].p,H[h]%G[j].p]])];return;}}}
 }
 function visit(i,left,c){
  nodes++;if(best!==null&&c>=best)return;
  const max=G.map((g,j)=>used[j]?0:(g.any&left)?Math.max(1,...(M.indexOf(j)>=i?g.multi.map(x=>pc(x&left)):[])):0).sort((a,b)=>b-a); let n=pc(left),need=0; while(n>0&&max[need]>0)n-=max[need++];if(n>0)return;let z=c;for(let j=0;need&&j<G.length;j++)if(!used[j]&&(G[j].any&left)){z*=BigInt(G[j].p);need--;}if(need||z>=best)return;
  if(!left||i===M.length){finish(left,c);return;}
  const j=M[i],p=G[j].p;
  for(const m of G[j].multi)if(pc(m&left)>1){
   used[j]=true;chosen.push([p,H[31-Math.clz32(m&-m)]%p]);
   visit(i+1,left&~m,c*BigInt(p));chosen.pop();used[j]=false;}
  visit(i+1,left,c);
 }
 visit(0,(1<<H.length)-1,6n);
 if(!witness||witness.some(([p,r])=>E.some(e=>e%p===r))
   ||H.some(h=>!witness.some(([p,r])=>h%p===r))
   ||new Set(witness.map(x=>x[0])).size!==witness.length
   ||witness.reduce((a,[p])=>a*BigInt(p),6n)!==best)throw Error("bad witness");
 return [String(best),nodes,witness];
}

function get(w){const E=[0,4];for(let a of w)E.push(E.at(-1)+6*+a);return {E,H:Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2)};}
const ab=["1212221","1222121"];
for(const [x,y,d,m] of [[0,1,228,"304250263527210"],[1,0,192,"3707948398815570"]]){
 const A=get(ab[x]),B=get(ab[y]),E=A.E.concat(B.E.map(a=>a+d)),H=A.H.concat(B.H.map(a=>a+d));
 const [v,nodes,proof]=exact(E,H,m);console.log({x,y,d,v,nodes,holes:H.length,proof});if(v!==m)throw Error(v);
}
```
