# Exact raw-query budgets on the wheel through 47

[Linked-wheel seed acquisition](https://github.com/eliottcassidy2000/math/blob/1239eab974f3d98f9a45d31f5b04348d96614ac6/research/gilbreath-row110-linked-wheel-online-acquisition.md) gets the exact integer row 110 from the standard bands on the actual tape with just 44 online queries, without reconstructing every raw gap. Here is the exact worst-case price of the **different goal of reconstructing every hidden gap** on that same wheel. The insights are to factor at inferred singleton layers and solve the tiny exact decision tree separately inside each factor.

The observations are initial position 3, the given bin at every gap, and avoidance of proper multiples of every odd prime through 47. No right endpoint or intermediate prime positions are supplied. There are 262,144 gaps. Both bin models below have a unique possible terminal position, 3,681,151, inferred by the wheel.

| Supplied gap bins | Bits with unrestricted yes/no questions | Exact minimax number of individual gap queries | Queries on actual tape, fixed optimal tie rule |
|---|---:|---:|---:|
| Consecutive pairs {1,2}, {3,4}, … | 13,722 | **14,542** | 13,890 |
| Same-parity pairs in standard four-wide bands, with 1 and 2 fixed | 13,102 | **13,955** | 13,331 |

For opposite-parity bins, [injectivity of the full row-110 parity word](https://github.com/eliottcassidy2000/math/blob/b764de413d3cb5269a74caaf0067cfced93ef5eb/research/hadamard-gilbreath-mod3-bins-global-seed-injectivity.md) already holds under mod 3 and hence under this stronger wheel. Thus the first-row minimax numbers also apply if the goal is exact seed **parity** rather than input recovery. No such equivalence is asserted for the same-parity model; its seed parity is supplied by the bins, while its integer seed can be much cheaper than recovering all raw gaps.

## Exact decomposition

Propagate all possible **integer positions** through the bin choices. If a layer has one position, every surviving path has passed through that position; reaching it does not depend on any earlier choice except through that known position. Cut at every such layer. This gives a Cartesian product of local alternatives, not an independent box of gap-by-gap alternatives. With the standard bins there are 220,057 singleton layers, maximum cut-to-cut length ten, and 11,881 factors with a choice. At most four positions are ever live in a layer. For consecutive pairs the maximum length is 15 and there are 12,477 ambiguous factors.

For each local list, reduce after each query to a subset of the listed path words. Its exact worst-case cost is one plus the minimum, over nonconstant coordinate queries, of the larger of its two child costs. Costs add across inferred cuts: the upper bound runs local optimal trees, and an adversary can choose a worst remaining answer independently in each factor, even when queries interleave. A global binary rank gives the unrestricted bit count. The replay uses exact integers in the product of the local numbers of paths.

For example, a standard-band factor between the *inferred* positions 34,537 and 34,589 has four legal paths, one for each choice of which one of its four gaps takes the upper value. Two arbitrary binary questions identify the path, but any individual gap query splits it 1 versus 3; three are necessary. In the consecutive-pair model there is the complemented four-choice factor from 116,293 to 116,359. There are 115 standard-bank and 103 opposite-parity factors where an optimal coordinate tree needs more than the local unrestricted bit count.

```js
function decisionCensus(N,tests,band=1){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
 for(let v=3;v<S.length&&P.length<N+1;v+=2)if(!S[v]){P.push(v);for(let k=v*v;k<S.length;k+=2*v)S[k]=1;}
 const H=P.slice(1).map((v,i)=>(v-P[i])/2),lo=H.map(g=>band===1?g-1+(g&1):(g<3?g:g-((g-3)&2)));
 const good=new Uint8Array(P.at(-1)+4*N+10).fill(1);
 for(const q of tests)for(let j=3*q;j<good.length;j+=2*q)good[j]=0;
 let A=new Map([[3,1n]]),old=0,solo=0,long=0,max=0,multi=0,rich=0,counts={},bitsLocal=0,global=1n,lastP=3,rawWorst=0,rawActual=0,lossBlocks=0,pin=null;
 const bits=x=>x<=1n?0:(x-1n).toString(2).length;
 for(let i=0;i<N;i++){
   const B=new Map();
   for(const [p,C] of A)for(let z=0;z<=(band===1||H[i]>=3?1:0);z++){
    const w=p+2*(lo[i]+band*z);if(good[w])B.set(w,(B.get(w)??0n)+C);
   }
   A=B;if(!A.has(P[i+1]))throw Error("lost true prime");
   max=Math.max(max,A.size);
   if(A.size===1){
    solo++;long=Math.max(long,i+1-old);
    const [[p,c]]=A;global*=c;bitsLocal+=bits(c);
    if(c>1n){
     const L=i+1-old,opts=[];
     function rec(t,w,mask){
       if(t===L){if(w===p)opts.push(mask);return;}
       for(let z=0;z<=(band===1||H[old+t]>=3?1:0);z++){
        const v=w+2*(lo[old+t]+band*z);
        if(v<=p&&good[v])rec(t+1,v,mask|(z<<t));
       }
     }
     rec(0,lastP,0);
     if(BigInt(opts.length)!==c||opts.length>29)throw Error("block census");
     const patterns=Array.from({length:L},(_,t)=>opts.reduce((m,w,j)=>m|(((w>>t)&1)<<j),0));
     const all=(1<<opts.length)-1,memo=new Map(),pick=new Map();
     function D(M){
      if(!(M&(M-1)))return 0;
      if(memo.has(M))return memo.get(M);
      let f=Infinity,b=-1;
      for(let t=0;t<L;t++){
       const u=M&patterns[t],v=M^u;if(!u||!v)continue;
       const k=1+Math.max(D(u),D(v));if(k<f){f=k;b=t;}
      }
      memo.set(M,f);pick.set(M,b);return f;
     }
     const cost=D(all);rawWorst+=cost;
     if(cost>bits(c)){lossBlocks++;pin??={old,end:i+1,from:lastP,to:p,opts,cost,lo:lo.slice(old,i+1)};}
     let M=all;
     while(M&(M-1)){
      const t=pick.get(M);if(t<0)throw Error('bad strategy');
      const u=M&patterns[t];M=H[old+t]===lo[old+t]?M^u:u;rawActual++;
     }
     if(opts[Math.log2(M)]!==H.slice(old,i+1).reduce((m,x,j)=>m|((+(x!==lo[old+j]))<<j),0))throw Error("actual decode");
    }
    old=i+1;lastP=p;
    if(c>1n)rich++;if(c>2n)multi++;
    const key=c.toString();counts[key]=(counts[key]??0)+1;
    A.set(p,1n);
   }
 }
 const count=global*[...A.values()].reduce((a,b)=>a+b,0n),atEnd=global*(A.get(P.at(-1))??0n);
 return {tests,band,bits:bits(count),endBits:bits(atEnd),endChoices:A.size,solo,long,max,rich,multi,bitsLocal,rawWorst,rawActual,lossBlocks,pin,counts};
}
const W=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const a=decisionCensus(262144,W,1),b=decisionCensus(262144,W,2);
if(a.endChoices!==1||b.endChoices!==1||a.bits!==13722||b.bits!==13102||
a.rawWorst!==14542||b.rawWorst!==13955||a.rawActual!==13890||b.rawActual!==13331)
throw Error("ledger mismatch");
```
