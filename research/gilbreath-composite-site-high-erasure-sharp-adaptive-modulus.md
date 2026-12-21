# Close high-erasure adaptive modulus frontier by two-success peeling
2026-12-21. Completes the [whole-site frontier](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/gilbreath-composite-site-all-whole-erasure-frontier.md) at s=21,22,23. Same planted-panel model, distinct physical sites, truthful surviving residues, flagged whole-site erasures. The ninth block has 29 sites in the union of two 25-site panels, with 21 shared sites.

**At the exact worst-attempt budget 10+s, for each s=21,22,23 the smallest largest modulus is 11,468,047=17·31·47·463.** At s=24 it is 34,404,141 as already proved. Thus the high-erasure adaptive frontier can actually use LESS modulus than the minimum-budget fixed frontier (or the sharp single-success budget at s=20). It permits one extra successful overlap report.

## Abstract two-success peeling law
Focus on overlap: all eight isolated blocks require a success each, so worst allowance is s+2 attempts here. If two successful truthful reports have not yet certified the block, adversary can spend any remaining erasure allowance on subsequent attempts, forcing at least three successes and violating s+2. This remains true if one interleaves isolated blocks. It follows every successful primary must either certify alone or leave enough distinct compatible backup sites, each individually able to finish in combination with that primary.

At a stage with r erased primaries and no success, allowable primary site a with read m is **viable** if it certifies alone or has at least s−r+1 remaining other sites b with some read n that finishes together with (a,m). Necessity follows by erasing all possible completions first when there are too few. Sufficiency is to query a, if erased remove it and recurse, if successful try the compatible backups until one succeeds. A primary which already certifies needs no backup.

Greedy peeling is exact: if a viable site is moved to the front of any successful all-erasure ordering, every earlier site from that ordering remains viable (the additional deleted site removes at most one backup, and the threshold decreases by one). Its chosen modulus may be kept. The same argument holds if the chosen site originally lay outside the first s+1. Thus any viable choice is safe, and getting stuck proves impossibility.

## Two different compatibility graphs for rigorous upper and lower
A single-site modulus m rejects the set C(a,m) of tapes via the prime-factor veto rule. The upper search uses only literal union: C(a,m)∪C(b,n)=all tapes. That suffices even without using CRT consistency between the two reads. For a lower search we allow a deliberately stronger rule: also reject every tape in a panel meeting both sites for which the two candidate start shifts S_a−O_a and S_b−O_b differ as INTEGERS. This includes every actual extra CRT rejection: equality of those shifts precludes any inconsistency modulo gcd(m,n), at every prime power. Thus the lower graph is a relaxation, not an incorrect assumption of independent same-prime reads. Any actual pair certificate is included. Prime powers do not affect either graph's individual veto masks; every primary/secondary mask can be represented by its least squarefree product.

Generate all nonredundant individual masks whose prime product <=11468047 at each site. Dominance prune masks that are subsets of a cheaper mask; valid for both graphs because the extra relaxed rejection depends only on the site pair. Then at ceiling 11468046 the relaxed greedy search gets stuck after four erased primaries, for all three s values. At ceiling 11468047 the literal-union search succeeds for all three. This establishes exact thresholds including any shared-prime CRT repair. The following fully reproducible core uses the 30 and116 deduplicated tapes from the earlier wheel replay.

```js
// rows are generated exactly as in the predecessor composite-site proof.
const A=rows.find(r=>r.p===435817),B=rows.find(r=>r.p===435859);
const sites=[...new Set([...A.S,...B.S])].sort((a,b)=>a-b);
const EX=new Set([...A.S,...B.S]), N=A.bad.length+B.bad.length, FULL=(1n<<BigInt(N))-1n;
const MAX=11468047,tr=primes.filter(p=>p<=1500);
function factors(n){let a=[];for(const q of tr){if(q*q>n)break;
 if(n%q===0){if(!EX.has(q))a.push(q);while(n%q===0)n/=q;}}
 if(n>1&&!EX.has(n))a.push(n);return a}
function masks(site){let M=new Map(),base=0;
 for(const r of [A,B]){let i=r.S.indexOf(site);
 if(i>=0)for(let j=0;j<r.bad.length;j++){let O=r.bad[j],bit=1n<<BigInt(base+j);
 for(const q of new Set(O.flatMap(x=>factors(site-O[i]+x))))M.set(q,(M.get(q)||0n)|bit);}
 base+=r.bad.length;}
 const L=[...M].sort((a,b)=>a[0]-b[0]),out=new Map();
 function rec(i,p,z){if(!out.has(z)||p<out.get(z))out.set(z,p);
 for(let j=i;j<L.length;j++){let [q,b]=L[j];if(q*p>MAX)break;
 if((z|b)!==z)rec(j+1,q*p,z|b)}}
 rec(0,1,0n);
 let R=[];for(const [z,p] of [...out].sort((a,b)=>a[1]-b[1])){
 if(!R.some(([v,c])=>(v|z)===v&&c<=p))R.push([z,p]);}return R;
}
const bank=sites.map(masks);
const extra=sites.map(a=>sites.map(b=>{let z=0n,base=0;
 for(const r of [A,B]){let i=r.S.indexOf(a),j=r.S.indexOf(b);
 if(i>=0&&j>=0)for(let k=0;k<r.bad.length;k++){
 let O=r.bad[k];if(a-O[i]!==b-O[j])z|=1n<<BigInt(base+k);}
 base+=r.bad.length;}return z;}));
function peel(M,s,relax){let opts=bank.map(L=>L.filter(([z,p])=>p<=M)),rem=new Set(sites.map((_,i)=>i));
 let order=[];
 for(let r=0;r<=s;r++){let pick=null;
 for(const a of rem){for(const [z,p] of opts[a]){
 let n=0;
 if(z!==FULL){for(const b of rem)if(b!==a&&opts[b].some(([v,c])=>
 (z|v|(relax?extra[a][b]:0n))===FULL))n++;
 if(n<s-r+1)continue;}
 pick=a;order.push([sites[a],p===1?2:p,z===FULL,n]);break;}
 if(pick!==null)break;}
 if(pick===null)return {ok:false,stage:r,order};
 rem.delete(pick);}
 return {ok:true,order};
}
for(const s of [21,22,23]){
 let lo=peel(MAX-1,s,true),hi=peel(MAX,s,false);
 if(lo.ok||lo.stage!==4||!hi.ok)throw Error("adaptive cutoff");
}
```

At one boundary the lower greedy prefix is 435679,435731,435733 (each already individually certifying), then 435763 (its best compatible-backup count is sufficient at that stage), and then no candidate. The upper can start 435577 modulo 11468047, with 24 compatible distinct backups. A mask represented by modulus1 in the combinatorial search is simply a redundant parity-only read modulo2 in the actual protocol. Every actual successful union pair uses the explicitly computed squarefree moduli, all allowable on the planted data.

This closes the precision gap left in the predecessor theorem: at s21..23, two successful reads allow a cheaper shared adaptive scheme than forcing one report to settle the overlap. No Gilbert–Breath infinite conclusion or arbitrary tape guarantee is inferred.
