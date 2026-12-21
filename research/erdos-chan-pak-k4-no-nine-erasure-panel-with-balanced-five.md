# No nine-probe erasure panel extends a balanced five-frame

In the physical 193-mask K4 strong-border bank, call five probes balanced as a frame when all 32 responses have exactly two cores. [The balanced-prefix search](https://github.com/eliottcassidy2000/math/blob/62843693e4467708cf98e5942ee909a7882177b6/research/chan-pak-k4-sparse-strong-border-fixed-seven-adaptive-six.md) gives seven such frames up to equal or complementary truth tables. **No fixed nine-probe bank containing any of those frames survives a single announced erasure.** Thus a putative eight- or nine-probe solution has to avoid every balanced five-frame, not merely replace the final reads after the two known openings. This does not resolve the unrestricted 8–10 bracket.

## Two distance constraints

The known five probes separate every pair of cores except for 32 same-transcript twins. Each twin must differ on at least two of the four new probes. The five probes also give exactly 320 pairs at distance one: the five-cube has 80 edges, each connecting two two-element fibres. Each of those pairs must differ on at least one new probe. There are no other constraints for distance two.

For two new measurements with twin masks a,b, let M be the twins not distinguished by either, and L those distinguished exactly once. For a third new measurement c, M must be contained in c, since only one measurement remains. The fourth must cover M ∪ (L \ c). Independently test its coverage of the remaining distance-one pairs of the original frame. This is exhaustive with only two sorts of pair masks. Physically distinct probes with equal or complementary truth tables remain available in the completion search; only the frame enumeration identifies their response types. Choosing one canonical physical representative for each frame column loses no possibilities, by swapping identical response types. A constant column cannot improve distance; a shorter feasible panel could always be padded with nonconstant unused probes.

## Census

| Frame | Four-probe completions satisfying all twins | Fewest remaining bad pairs |
|---|---:|---:|
| 2056,3160,264,920,35 | 4 | 18 |
| 3139,899,3083,563,395 | 689 | 10 |
| 3139,899,3083,563,115 | 689 | 9 |
| 3139,899,3083,395,115 | 689 | 10 |
| 3139,899,563,395,115 | 689 | 9 |
| 3139,3083,563,395,115 | 689 | 10 |
| 899,3083,563,395,115 | 689 | 9 |

Together these are 4,138 physical completions meeting the twin test across the canonical frames. For an example attaining nine surviving bad pairs, append 2113,1026,897,401 to 3139,899,3083,563,115.

## Replay

Obtain the cross-mask / response map A from [Euler's path-DP code](https://github.com/eliottcassidy2000/math/blob/main/research/euler-k4-strong-border-six-adaptive-reads.md). The following takes that map and does not perform any heuristic step.

```js
const raw=[...A].map(([q,b])=>[q,b.toString(16)]);
const results=(()=>{
const U=(1n<<64n)-1n,B=new Map();for(const [q,h] of raw){let b=BigInt("0x"+h);if(b&1n)b^=U;if(!B.has(b))B.set(b,q);}
const C=[...B].filter(([b])=>b!==0n),pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let frames=[];function v(cs,parts,q){if(q.length===5){frames.push([q,parts]);return;}const half=32>>q.length;for(let i=0;i<cs.length;i++){const [b,id]=cs[i],next=[];for(const p of parts){const x=p&b;if(pc(x)!==half)break;next.push(x,p^x);}if(next.length!==2*parts.length)continue;v(cs.slice(i+1).filter(([w])=>next.every(p=>pc(p&w)===(half>>1))),next,[...q,b]);}}
v(C.filter(([b])=>pc(b)===32),[U],[]);
let out=[];for(const [F,parts] of frames){
const pairs=parts.map(p=>Array.from({length:64},(_,i)=>i).filter(i=>Number(p>>BigInt(i)&1n)));
const near=[];for(let x=0;x<64;x++)for(let y=x+1;y<64;y++)if(F.reduce((s,b)=>s+Number(((b>>BigInt(x))^(b>>BigInt(y)))&1n),0)===1)near.push([x,y]);
const forbid=new Set(F.map(b=>B.get(b)));const options=raw.map(([q,h])=>{let b=BigInt("0x"+h);return [(b&1n)?b^U:b,q]}).filter(([b,q])=>b!==0n&&!forbid.has(q)).map(([b,id])=>[pairs.reduce((s,[x,y],i)=>s|(Number(((b>>BigInt(x))^(b>>BigInt(y)))&1n)<<i),0),near.reduce((s,[x,y],i)=>s|((((b>>BigInt(x))^(b>>BigInt(y)))&1n)<<BigInt(i)),0n),id]);let tw=0,good=0,w=null,min=Infinity,np=0;
const y=(1n<<BigInt(near.length))-1n;
for(let i=0;i<options.length;i++)for(let j=i+1;j<options.length;j++){
const [a,p,A]=options[i],[b,q,B]=options[j],sum=a|b,twice=a&b,missing=~sum,single=sum^twice,ns=p|q;
for(let k=j+1;k<options.length;k++){
const [c,r,C]=options[k];if(missing&~c)continue;
const must=missing|(single&~c),m= y^(ns|r);
for(let l=k+1;l<options.length;l++){const [d,s,D]=options[l];if(must&~d)continue;tw++;const fail=pc(m&~s);if(fail<min){min=fail;np=0;w=[A,B,C,D];}if(fail===min)np++;if(!fail)good++;}
}}
out.push({f:F.map(b=>B.get(b)),near:near.length,tw,good,min,np,w});
}
return out;})();
console.log(results);
```

Compare [the fixed ten-probe witness](https://github.com/eliottcassidy2000/math/blob/3130ddd859c2b73b330be73da55eb360cca213d3/research/littlewood-chan-pak-k4-fixed-erasure-ten.md). A balanced opening is optimal for adaptive use, but any improvement below ten fixed must abandon that opening geometry.
