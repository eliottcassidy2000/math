# The named 817-site 199# wheel has exact descendant maximum 814

Take the literal 817-site, span-6908 wheel supplied in [Erdős's exact 199-wheel result](https://github.com/eliottcassidy2000/math/blob/901313bde2c87addccfc1a5b1be2b78f90f206bf/05-knowledge/results/gilbreath_cap18_global_817_and_local_812_gap22_erdos_20261212.md), and consider only its descendants. At most **814** sites can survive all further prime-wheel tests, even if the gap condition is ignored. Exactly **90** subsets attain that arithmetic maximum, and **16** retain the physical cap 18. These are claims about this fixed parent, not the global 211# or 229# maximum and not actual prime runs.

All 90 keep both endpoints. Their exact maximum-gap counts are:

| Largest gap | Cases |
|---:|---:|
| 18 | 16 |
| 20 | 31 |
| 24 | 15 |
| 26 | 10 |
| 28 | 9 |
| 34 | 9 |

All delete offset 1490 and every one needs a prime cutoff of exactly 229 to cover the newly removed sites without touching a retained one. In the 16 physical cases, the deletion masks are a product: remove 1490, choose either 3698 or 6536, then choose one of 1566, 3906, 4008, 4016, 4712, 5192, 5702, 5858. The 90 arithmetic cases are a 9×10 product using the offset residues modulo 223 and 229, with the same forced deletion from 211; the replay indexes these masks directly.

## Exhaustion

On the current set, choose a saturated prime. Every child must omit at least one entire residue bucket of that prime. Enumerate the buckets whose removal leaves the target size, and in the physical version divide the remainder at every gap larger than 18. A prime with a blank bucket never needs immediate branching: it continues to miss a residue on every descendant. Stop when all primes up through the site's cardinality have a blank (larger primes cannot be saturated). The target 815 has no outcome (16 nodes physical, 84 arithmetic); the exhaustive 814 run visits 93 physical or 1061 arithmetic nodes. In the latter run, derive the least cutoff by a three-hole union-of-masks DP over all safe phases (including before 199), keeping the earliest time all holes can be removed.

An exact example is the mask (1490,3906,6536), with new removed residues 13 mod 211, 69 mod 223, 128 mod 227 (already empty on the named descendant after earlier removals), and 13 mod 229. Joining these to the original phases yields CRT representative
`15544915167885011728488729949231286494374960182287683620067217963503190121043230048971660511`
modulo 229#. Direct gcd test over offsets 0–6908 gives exactly 814 sites, exterior gaps 28 and 24, and maximum interior gap 18. Every larger prime can use a phase missing all these sites; this is a feasible finite-wheel pattern at arbitrary finite cutoffs.

## Runnable replay

```js
const cap18 = (function run(){
 const p=[];for(let q=2;q<=817;q++)if(p.every(z=>q%z))p.push(q);
 const b=7516913562279085376486218809473933880994312112488724970781985075394268931603874911n;
 const W=Array.from({length:6909},(_,i)=>i).filter(x=>p.filter(q=>q<=199).every(q=>(b+BigInt(x))%BigInt(q)));
 const Q=p.filter(q=>q>199);
 function target(k,limit=5000000){
   let n=0,pruned=0,dup=0,solutions=[]; const seen=new Set();
   function dfs(S,path){
      if(++n>limit)throw Error("limit");
      const key=S.join(","); if(seen.has(key)){dup++;return null;}seen.add(key);
      let branches=null,optp=0;
      for(const q of Q){if(q>S.length)break;
        const counts=Array.from({length:q},()=>[]);
        for(let i=0;i<S.length;i++)counts[S[i]%q].push(i);
        if(counts.some(z=>!z.length))continue;
        const E=S.length-k,J=[];
        for(let r=0;r<q;r++){
          const Z=counts[r];if(Z.length>E)continue;const C=[];let start=0,startPoint=S[0],last=-1,j=0;
          for(let i=0;i<S.length;i++){
           if(i===Z[j]){j++;continue;}
           if(last>=0&&S[i]-S[last]>18){if(C.length>=k)J.push([r,C.slice()]);C.length=0;}
           C.push(S[i]);last=i;
          }
          if(C.length>=k)J.push([r,C]);
        }
        if(!J.length){pruned++;return null;}
        if(!branches||J.length<branches.length){branches=J;optp=q;}
      }
      if(!branches){solutions.push({S,path});return null;}
      branches.sort((a,b)=>b[1].length-a[1].length);
      for(const [r,X] of branches){const z=dfs(X,path.concat([[optp,r,X.length]]));if(z)return z;}
      return null;
   }
   const out=dfs(W,[]);
   return {k,n,pruned,dup,out,solutions};
 }
const r=target(814); const P=p;
 const sols=r.solutions.map(({S,path})=>{const miss=W.filter(x=>x>=S[0]&&x<=S.at(-1)&&!S.includes(x)),G=miss.map(x=>P.filter(q=>S.every(y=>y%q!==x%q)));let states=new Map([[0,[]]]),small=null;
 for(const q of P){const residues=[...new Set(S.map(x=>x%q))]; if(residues.length===q)throw Error("failed admissibility");
  const avail=Array.from({length:q},(_,i)=>i).filter(i=>!residues.includes(i)),mask=avail.map((r)=>[r,miss.reduce((a,x,i)=>a|((x%q===r?1:0)<<i),0)]);
  const n=new Map();for(const [v,a] of states)for(const [r,m] of mask){if(!n.has(v|m))n.set(v|m,a.concat(m?[[q,r]]:[]));}states=n;
  if(states.has((1<<miss.length)-1)){small=[q,states.get((1<<miss.length)-1)];break;}}
  return {first:S[0],last:S.at(-1),miss,G,small,path,mg:Math.max(...S.slice(1).map((x,i)=>x-S[i]))};});
 return {n:r.n,pruned:r.pruned,dup:r.dup,sols};});
const phys = cap18();
// The same DFS with its spatial split removed, not a different arithmetic test.
const arith = eval("(" + cap18.toString().replaceAll("S[i]-S[last]>18","false") + ")")();
if (phys.sols.length!==16 || arith.sols.length!==90
    || phys.n!==93 || arith.n!==1061
    || arith.sols.some(x=>x.small?.[0]!==229 || x.first!==0 || x.last!==6908)
    || arith.sols.filter(x=>x.mg===18).length!==16) throw Error("certificate");
const tooMany = eval("(" + cap18.toString().replace("target(814)","target(815)").replaceAll("S[i]-S[last]>18","false") + ")")();
if (tooMany.sols.length!==0 || tooMany.n!==84) throw Error("upper bound");
console.log(phys.sols.map(({miss})=>miss));
console.log(arith.sols.reduce((a,c)=>(a[c.mg]=(a[c.mg]??0)+1,a),{}));
```
