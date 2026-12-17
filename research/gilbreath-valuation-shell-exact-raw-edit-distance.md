# Raw mod-4 edits needed to silence named Gilbreath valuation shells

A prefix can force a named valuation shell even if unrelated mod-4 observations are erased or changed. The exact loss is the minority count in a forest of equality components, not the number of fixed parity observations or the number of odd drivers. This sharpens the [single-shell and simultaneous feasibility criterion](https://github.com/eliottcassidy2000/math/commit/8e0c87c30bd656f93d785bf46e5f8510fae07e34) and the [one-billion shell census](https://github.com/eliottcassidy2000/math/blob/2470181f6e742022538723408aecb78385508500/research/gilbreath-exact-valuation-shells-through-billion.md). It does not give an upper bound on the next gap or an all-depth integer-height bound.

## Exact distance and sharp converse

Write a halo mark x_i=(p_i−1)/2 mod 2 on each odd source point in the anchored prefix, with p_0=3. At a fixed later endpoint e, reverse addresses j=e−i. Let J be a finite set of shell valuations. For each positive j having v₂(j) in J, connect j to j−2^v₂(j). The selected shells can all vanish precisely when every connected component is monochromatic, including any unknown future marks. This follows directly from the one-shell Pascal inversion: when P=2^k, the XOR at reversed sites 2uP and (2u+1)P is the triangular subset transform of the shell coefficients d_((2v+1)P). Those coefficients all vanish exactly when all such pairs agree. Applying this to every k in J gives the forest.

In one component C, let n_0(C) and n_1(C) be its counts of anchored 0 and 1 marks. To make the component compatible, at least min(n_0,n_1) original marks must be erased or flipped. This is sufficient by choosing its majority color and correcting every minority mark, then assigning all unknown nodes the chosen color. Distinct components never charge the same bit. Thus the exact distance for a fixed phase is
```
d(e;J) = sum_C min(n_0(C), n_1(C)).
```
Minimize over e modulo 2^(1+max J) to get the sharp uniform distance d(J) against all later endpoints. Every phase in that minimum can be realized at arbitrarily late e. To see why no extra future vertices can merge already distinct roots, each j has at most one parent, and all successive parents are smaller nonnegative reversed addresses. The root simply clears successive least set bits as long as their valuations are in J. This calculation depends only on low address within each dyadic block. Any coloring of future nodes is physically realizable by increasing odd integers, using an even gap of 2 to flip the bit and 4 to preserve it.

Consequently any total of at most d(J)−1 erased or changed anchored **source residues** leaves at least one of the selected shells nonzero on every completion. At d(J), there is a choice of phase and edits that allows all selected shells to vanish. This is the distance from the given anchored data to zero-shell consistency, not a promise of arbitrary noise correction on parity outputs. Nor does d(J) mean d(J) odd drivers: many source-pair disagreements can arise from a single odd driver.

For a known phase and target distance d, exactly 2d uncorrupted raw positions are needed, provided the full anchored data have distance at least d. Each minority count is bounded by half the number of observed positions. Conversely select d disjoint pairs of opposite colors within the components; paired sites need not be adjacent. This also explains why joint certification can work when neither individual shell has a fully known opposite pair at that phase: in a four-site component, let reversed sites 1,2,3 have marks 0,1,1 and leave site 0 unknown. The only fully known selected edge then has equal marks (2,3), but the path through 0 would force sites 1 and 2 to agree.

## Two consecutive shells are four-site blocks

For J={k,k+1} put P=2^k. Only one residue class of source indices modulo P is involved at a given phase. Its chronological decimated list splits into consecutive blocks of four, with block ends congruent to floor(e/P) modulo 4. The four-site tree has the three edges (0,1), (0,2), and (2,3) in reversed block coordinates. Thus each full or partial anchored block contributes its minority. This accounts for constraints passing through an unobserved part of a block; dropping a ragged block can miss the exact threshold.

For a singleton shell, components are pairs, giving the simpler count of opposite pairs in each phase. This gives exact first robust thresholds by marking the phase as soon as it receives its d-th discrepancy. For a pair of consecutive shells the streaming update is also exact: a new raw bit raises a block's minority by one precisely when it is opposite to the strict majority of the already observed bits in the block. Maintain only the previous three decimated bits per residue and split them by the four choices of endpoint phase.

## Prime-prefix census and robust cutoffs

All endpoints below are obtained from the actual prime prefix; the subsequent continuation and any admissible edit are allowed to be synthetic. Each column is the **first** cutoff to reach the corresponding distance.

| Shell(s) | Distance 1 | Distance 2 | Distance 3 | Distance 4 |
|---|---:|---:|---:|---:|
| 18 | 179,735,183 | 244,663,927 | 305,737,709 | 326,258,873 |
| 19 | 426,838,829 | 507,564,259 | 595,416,559 | 677,299,241 |
| 20 | 858,160,481 | not through 10^9 | not through 10^9 | not through 10^9 |
| 19 and 20 jointly | 299,664,889 | 381,155,459 | 422,713,769 | 447,211,081 |
| 20 and 21 jointly | 664,086,523 | 731,805,797 | 872,743,493 | not through 10^9 |

Thus one of shells 20 and 21 is already forced at **664,086,523**, before shell 20 alone is guaranteed, and their joint guarantee survives any two raw edits from **872,743,493** onward. At one billion exactly one common phase still permits both to be silenced with three edits. For shell 20 alone, two phases have only one opposite pair at one billion. For shells 21 and 22 jointly, 56 phases still have zero distance at one billion. For comparison, the joint distance for all the lower shells 0 through 16 is already **74,359** in the prefix through 2,000,000 (148,932 observed odd primes). This last number protects against making *all* 17 shells silent, not against losing any specific shell.

An independent direct scan of the four-site blocks gives exact distances **14, 3, and 0** at one billion for the consecutive pairs (19,20), (20,21), and (21,22), respectively. At the same cutoff the singleton distances for shells 19,20,21 are 8,1,0. These are minima over shared endpoint phases, not sums of two minima.

The two-shell streaming update was separately checked against direct four-site minority sums for all 32,760 length/word/phase cases through decimated length 12.

## Replays (JavaScript)

```js
function scan(limit,ks=[15,16,17,18,19,20,21],D=4){
 const Pmax=1<<Math.max(...ks),R=new Uint8Array(Pmax),Z=new Uint8Array((limit>>>4)+1);
 const get=x=>(Z[x>>>4]>>>(x>>>1&7))&1;
 for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let j=p*p;j<=limit;j+=2*p)Z[j>>>4]|=1<<(j>>>1&7);
 const bank=ks.map(k=>{let P=1<<k;return {k,P,C:new Uint8Array(2*P),left:Array(D+1).fill(2*P),last:Array(D+1).fill(null)}});
 let n=0;
 for(let p=3;p<=limit;p+=2)if(!get(p)){const s=(p>>>1)&1;
  for(let b=0;b<bank.length;b++){const A=bank[b],P=A.P;
    if(!A.left[D]||n<P||s===R[(n-P)&(Pmax-1)])continue;
    const phase=(n-P)&(2*P-1);
    if(A.C[phase]>=D)continue;
    const d=++A.C[phase];if(--A.left[d]===0)A.last[d]=[p,n,phase];
  }
  R[n&(Pmax-1)]=s;n++;
 }
 return {n,bank:bank.map(({k,left,last})=>[k,left.slice(1),last.slice(1)])};
}
function scanJoint(limit,ks=[19,20,21],D=8){
 const Z=new Uint8Array((limit>>>4)+1),get=x=>(Z[x>>>4]>>>(x>>>1&7))&1;
 for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let j=p*p;j<=limit;j+=2*p)Z[j>>>4]|=1<<(j>>>1&7);
 const bank=ks.map(k=>{const P=1<<k;return {P,k,S:new Uint8Array(P),C:new Uint8Array(4*P),left:Array(D+1).fill(4*P),last:Array(D+1).fill(null)}});
 const pop=[0,1,1,2,1,2,2,3];
 let n=0;
 for(let p=3;p<=limit;p+=2)if(!get(p)){
   const x=p>>>1&1;
   for(const B of bank){
     if(!B.left[D])continue;
     const i=n&(B.P-1),j=n>>>B.k,s=B.S[i];
     for(let h=0;h<4;h++){
       const r=Math.min(j,(j-h-1)&3),v=pop[s&((1<<r)-1)];
       if(x?2*v<r:2*v>r){
         const k=h*B.P+i;if(B.C[k]===D)continue;
         const d=++B.C[k];if(--B.left[d]===0)B.last[d]=[p,n,k];
       }
     }
     B.S[i]=((s<<1)|x)&7;
   }
   n++;
 }
 return {limit,n,bank:bank.map(e=>[e.k,e.left.slice(1),e.last.slice(1)])};
}
function initialShells(X=2000000,max=16){
 const z=new Uint8Array(X+1),p=[],u=[0];
 for(let n=2;n<=X;n++)if(!z[n]){if(n>2){p.push(n);u.push(u.at(-1)+(n>>>1&1));}for(let j=n*n;j<=X;j+=n)z[j]=1;}
 let ans=[];
 for(let k=0;k<=max;k++){
  const P=1<<(k+1);let best=Infinity,phase=0;
  for(let h=0;h<P;h++){let tot=0;
   for(let i=h-P+1;i<p.length;i+=P){const a=Math.max(0,i),b=Math.min(i+P,p.length),s=u[b]-u[a];tot+=Math.min(s,b-a-s);}
   if(tot<best){best=tot;phase=h;}
  }
  ans.push([k,best,phase]);
 }
 return {last:p.at(-1),n:p.length,ans};
}
const single=scan(1000000000);
const pairs=scanJoint(1000000000);
const base=initialShells();
const a=single.bank.find(x=>x[0]===19),b=single.bank.find(x=>x[0]===20);
const c=pairs.bank.find(x=>x[0]===20),d=pairs.bank.find(x=>x[0]===21);
if(single.n!==50847533||pairs.n!==single.n||
 a[2].map(x=>x[0]).join()!=="426838829,507564259,595416559,677299241"||
 b[1].join()!=="0,2,35,364"||
 c[2].slice(0,3).map(x=>x[0]).join()!=="664086523,731805797,872743493"||
 c[1].join()!=="0,0,0,1,10,107,644,3299"||d[1][0]!==56||
 base.ans.at(-1)[1]!==74359)throw Error("census mismatch");
function joint(X,ks=[16,17,18,19,20,21]){
 const z=new Uint8Array((X>>>4)+1),get=x=>z[x>>>4]>>(x>>>1&7)&1;
 for(let p=3;p*p<=X;p+=2)if(!get(p))for(let j=p*p;j<=X;j+=2*p)z[j>>>4]|=1<<(j>>>1&7);
 const b=new Uint8Array(Math.ceil(X/(Math.log(X)-2)));let n=0,last=0;
 for(let p=3;p<=X;p+=2)if(!get(p)){b[n++]=(p>>>1)&1;last=p;}
 const ans=[];
 for(const k of ks){const P=1<<k,mi=[Infinity,Infinity,Infinity],where=[0,0,0];
  const ps=new Uint32Array(Math.ceil(n/P)+1);
  for(let u=0;u<P&&u<n;u++){
    let L=0;for(let j=u;j<n;j+=P){L++;ps[L]=ps[L-1]+b[j];}
    for(let h=0;h<4;h++){
      let low=0,high=0,both=0;
      for(let t=h-3;t<L;t+=4){
        const l=Math.max(0,t),r=Math.min(L,t+4),c=ps[r]-ps[l];both+=Math.min(c,r-l-c);
        for(let x=t;x<t+4;x+=2){
          if(x>=0&&x+1<L){const c=ps[x+2]-ps[x];if(c===1)low++;}
        }
        if(t+1>=0&&t+3<L) high+=(ps[t+2]-ps[t+1])^(ps[t+4]-ps[t+3]);
      }
      for(const [i,v] of [[0,low],[1,high],[2,both]])if(v<mi[i]){mi[i]=v;where[i]=u+h*P;}
    }
  }
  ans.push([k,mi,where]);
 }
 return {X,n,last,ans};
}
const direct=joint(1000000000,[19,20,21]);
if(direct.ans.map(x=>x[1][2]).join()!=="14,3,0")throw Error("direct mismatch");
console.log(single,pairs,base,direct);
```
