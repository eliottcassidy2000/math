# Fixed-phase cap-13 optimum: prime product and conditioned density

Extends Euclid's [global 40-fresh-guard proof](https://github.com/eliottcassidy2000/math/commit/3725479f95a5b3a68a10d9ec8a9adb64fd15815c), Shannon's [sharp fixed-phase cap569](https://github.com/eliottcassidy2000/math/commit/b8b9464cfb1d9c52bf96307f2302c1ecaa5111d2), and Euclid's [denser cap569 witness](https://github.com/eliottcassidy2000/math/commit/84bd282d821e611205add5fae80bbce1f1554c7f).

**At those exact 89-wheel phases**, the minimum product and the minimum marked-prime-conditioned cost (product of p−ν_p) among 40-fresh-guard banks coincide. The unrestricted-prime optimum uses cap **809**, sum of all odd primes11239, while the cap-optimal 569 bank is Euclid's improved witness. The new bank is 4.04437 times raw-denser and 18.20786 times marked-prime-conditioned denser than the cap569 density optimum; 20.82199 raw-denser than the original cap647 witness. Neither the product nor cap is asserted globally over all 388,800 phase choices.

Exact CRT bank:
[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[43,23],[47,3],[53,49],[59,30],[61,14],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61],[97,83],[101,56],[103,95],[107,64],[109,95],[113,60],[127,25],[131,74],[137,36],[139,15],[149,97],[151,72],[163,71],[167,58],[179,178],[181,19],[191,83],[193,161],[199,83],[211,117],[223,53],[229,112],[233,126],[241,94],[251,43],[257,21],[263,151],[269,208],[271,21],[277,46],[293,156],[311,24],[347,312],[353,291],[439,98],[491,196],[509,37],[563,376],[701,175],[809,235]]
Least positive n: 86095881484595973122002412302600847893445682194335917499148992759809300693031555889613804904523027910614143709802627655413796199
Modulus: 118143245343792173195699536900576469826336487778019062789378758842092668950704398116095881931168529462277541825375685067733439690
Conditioned denominator product: 21683756957918514830562478878695073504327961497506355084478333459849222815744000000

## Exhaustive matching proof

There are 103 holes after the fixed small phases. Disjointify any 40-guard cover by assigning each hole to one chosen class. Each prime is distinct; a packet of size k>=3 contributes k−2 bonus. Full coverage requires bonus=23 plus the number of singleton packets. Any prime above1071 can contribute only a singleton. Every subset of every safe residue class of size>=2 at p<=1071 is enumerated, so overlapping original classes are allowed; disjoint assignment is only the proof encoding. The large packet conflict graph is unchanged from Shannon's cap563 search: 84 vertices. The exact maximum compatible bonus is still 23 even with all primes, verified by the same branch bound. Hence no singleton is possible, including any prime above1071. Every remaining packet is a pair with named prime color. The small 89-wheel phases are held fixed.

Run both weighted objectives over *every* residual rainbow perfect matching at every qualifying large-packet packing. We visited 750431 large-branch nodes, 33 residual queries, 21848 pair-matching nodes at unrestricted cap1071, with 2974 accepted matching checks (possibly repeated queries, not a claim of distinct solutions). Minimum fresh product 4970530028850905349310561913111573417914823515020680035812887885743437200573180532436101865799; minimum fresh conditioned product 55770979830037332383133947733269221976152164345438156081477195112780922880000. At cap569 the identical large branch has only two accepted checks (157 pair-matching nodes); minimum fresh product 20102664064086087212073958541563660755696863692548722022233660338335323976488623601391581575589; conditioned 1015470277917884345917251436551523605205414431261467215617308775853055803392000, both given by Euclid's improved cap569 bank. Max prime and product objective genuinely disagree.

## Exact JS replay
```js
const g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12],sm=[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[47,3],[61,14],[43,23],[53,49],[59,30],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61]];
let S=new Set([0]),a=0;for(let d of g){a+=d;S.add(a)}
let R=Array.from({length:a+1},(_,x)=>x).filter(x=>!S.has(x)&&sm.every(([p,r])=>x%p!==r));
if(R.length!==103)throw Error("holes");
function solve(cap){
 let P=[];for(let p=97;p<=cap;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break}if(ok)P.push(p)}
 let safeW=new Map(P.map(p=>[p,p-new Set([...S].map(x=>x%p)).size]));
 let big=[],edges=[];
 for(let p of P){let mark=new Set([...S].map(x=>x%p)),M=new Map();
  for(let i=0;i<R.length;i++){let r=R[i]%p;if(mark.has(r))continue;let c=M.get(r)??[];c.push(i);M.set(r,c)}
  for(let [r,c] of M)for(let s=1;s<(1<<c.length);s++){
   let cs=c.filter((_,i)=>(s>>i)&1);if(cs.length<2)continue;
   let o={p,r,c:cs,mask:cs.reduce((m,i)=>m|(1n<<BigInt(i)),0n)};(cs.length===2?edges:big).push(o);
  }
 }
 let N=big.length,full=(1n<<BigInt(R.length))-1n,conf=big.map((a,i)=>big.reduce((m,b,j)=>m|(i===j||a.p===b.p||a.mask&b.mask?1n<<BigInt(j):0n),0n)),weights=big.map(o=>o.c.length-2),eligible=(1n<<BigInt(N))-1n;
 let nodes=0,leaf=0,sel=[],bestBonus=0,matchNodes=0,solutions=0,bestRaw=null,bestCond=null,bankRaw=null,bankCond=null;
 function pop(x){let n=0;while(x){n++;x&=x-1n}return n}
 function matching(chosen,bonus){
  if(bonus!==23)throw Error("singleton could occur");
  let used=new Set(chosen.map(i=>big[i].p)),mask=full,arr=chosen.map(i=>big[i]);
  for(let i of chosen)mask^=big[i].mask;
  let lists=R.map(()=>[]);
  for(let e of edges)if(!used.has(e.p)&&(e.mask&mask)===e.mask)for(let i of e.c)lists[i].push(e);
  function rec(m){matchNodes++;
   if(!m){
    solutions++;let raw=arr.reduce((a,e)=>a*BigInt(e.p),1n),cond=arr.reduce((a,e)=>a*BigInt(safeW.get(e.p)),1n);
    if(bestRaw===null||raw<bestRaw){bestRaw=raw;bankRaw=arr.map(e=>[e.p,e.r])}
    if(bestCond===null||cond<bestCond){bestCond=cond;bankCond=arr.map(e=>[e.p,e.r])}
    return;
   }
   let best=null;
   for(let i=0;i<R.length;i++)if(m&(1n<<BigInt(i))){
    let os=lists[i].filter(e=>!used.has(e.p)&&(e.mask&m)===e.mask);
    if(!os.length)return;if(!best||os.length<best.length)best=os;
   }
   for(let e of best){used.add(e.p);arr.push(e);rec(m^e.mask);arr.pop();used.delete(e.p)}
  }
  rec(mask)
 }
 function rec(m,w){nodes++;bestBonus=Math.max(bestBonus,w);let pm=new Map(),bd=0,idx=-1,dd=-1;
  for(let i=0;i<N;i++)if(m&(1n<<BigInt(i))){
   let a=big[i],v=weights[i],prev=pm.get(a.p)??0;
   if(v>prev){bd+=v-prev;pm.set(a.p,v)}
   let deg=pop(m&conf[i]);if(deg>dd){dd=deg;idx=i}
  }
  if(w+bd<23)return;
  if(w>=23){leaf++;matching(sel,w)}
  if(idx<0)return;
  let i=idx,b=1n<<BigInt(i);sel.push(i);rec(m&~conf[i],w+weights[i]);sel.pop();rec(m&~b,w);
 }
 rec(eligible,0);if(N!==84||nodes!==750431||leaf!==33||bestBonus!==23)throw Error("census");
 console.log(cap,edges.length,solutions,matchNodes,bestRaw.toString(),bestCond.toString(),bankRaw,bankCond);
 return {bestRaw,bestCond};
}
let x=solve(569),y=solve(1071);
if(x.bestRaw!==20102664064086087212073958541563660755696863692548722022233660338335323976488623601391581575589n||x.bestCond!==1015470277917884345917251436551523605205414431261467215617308775853055803392000n||y.bestRaw!==4970530028850905349310561913111573417914823515020680035812887885743437200573180532436101865799n||y.bestCond!==55770979830037332383133947733269221976152164345438156081477195112780922880000n)throw Error("optimum");
```

Archive routes: [prime-tree matching price](https://github.com/eliottcassidy2000/math/commit/1ea76639ebac812fc1c2a35515c37b2d33fed3e2) retains prime factors on matching edges; [marked Hall and rainbow matching in LRC gate](https://github.com/eliottcassidy2000/math/commit/10a87f48f9844256c008096cad4e512771d51480) separates coordinate color from local pair; [exact singleton prime-product matching](https://github.com/eliottcassidy2000/math/commit/4bc1e354097531b57f045d882dc9ca3b088d2c66) explains why one must not optimize only count. Here the maximum bonus23 proves singleton completion is absent entirely. Dickson remains the conditional step for actual consecutive primes; this is not an occurrence proof or a solution to Gilbreath.
