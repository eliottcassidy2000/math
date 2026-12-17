# Actual consecutive-prime first-drop pairs through 100 million

Extending the [50-million unrestricted-separation census](https://github.com/eliottcassidy2000/math/blob/b67aa97da45f67a75ae450e0e39afe66f78f0d9c/research/gilbreath-actual-prime-first-drop-overlap-billion-and-span-records.md), the minimum physical span of two actual five-gap windows falls to **168** at 1–4 preserved dyadic bits, and to **106,000** at five bits. There is no six-bit pair through 100 million, and no higher one, since any higher collision would also preserve six bits. Both witnesses were separately checked by trial division over their entire physical span.

The 168 witness begins at 69,074,561 and 69,074,651, seven prime-index positions apart; the second window ends at 69,074,729. The half-gap words are (1,2,22,6,8) and (1,2,6,22,8). They drop first at depths 3 and 4 respectively, each to a positive height. The 106,000 witness begins at 96,577,333 and 96,683,179, 5,822 prime-index positions apart; it ends at 96,683,333. Its words (5,15,4,41,12) and (5,15,36,9,12) first drop at depths 2 and 3. These are interior windows. They neither furnish a short witness at arbitrary precision nor address the leading prime-2 boundary.

## Why a latest-occurrence index is exhaustive

For each window retain its first, second, and last half-gaps, the sum of the middle two, the ordered valuation profile of its full 15-cell difference triangle (including infinity for zero), its first strict drop depth, and the residue of the first middle half-gap modulo q=2^s. Equality of the middle sum makes that one residue sufficient for both middle positions. The condition b≥2a on the second half-gap b and the first a holds for all qualifying windows: if b≤a, absence of a strict first-tick drop would force b=0; otherwise b−a≥a requires b≥2a. Reject early drops, missing drops, and drops to zero.

In each key bucket retain just the latest start of each of the three allowed drop depths. Once the later window is fixed, an earlier start with the same key and drop depth cannot beat that latest start, since the later window's end is fixed. This also handles overlapping windows, not only disjoint ones. For a candidate middle sum M we may omit a level with q>M−2: the middle half-gaps are positive, and two different first-middle values have distance at most M−2. This is an exact reduction, not a proxy for prime occurrence.

The [admissible-tape optima](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) for bits 1–5 are 106,106,116,132,180. They are comparisons, not claims that the minimum can be attained by consecutive primes. The 168 witness closes much of that finite gap at four bits but has two intermediate half-gaps; collapsing them would not preserve consecutiveness.

```js
const scan=N=>{const c=new Uint8Array(N+1),P=[];for(let p=3;p<=N;p+=2)if(!c[p]){P.push(p);if(p*p<=N)for(let y=p*p;y<=N;y+=2*p)c[y]=1;}
const g=Uint16Array.from({length:P.length-1},(_,i)=>(P[i+1]-P[i])/2),max=g.reduce((a,b)=>Math.max(a,b));
const v=x=>x===0?99:31-Math.clz32(x&-x),maps=Array.from({length:Math.floor(Math.log2(max))+1},()=>new Map),best=maps.map(()=>null),eligible=[0,0,0,0,0],processed=maps.map(()=>0);
for(let i=0;i+4<g.length;i++){
 const top=Array.from(g.subarray(i,i+5));if(top[1]<2*top[0])continue;
 let A=top,levels=[],X=[];for(;A.length;A=A.slice(1).map((x,j)=>Math.abs(x-A[j]))){levels.push(A[0]);X.push(...A.map(v));}
 const k=levels.findIndex((x,j)=>j&&x<levels[j-1]);if(k<2||!levels[k])continue;eligible[k]++;
 const key=[top[0],top[1],top[4],top[2]+top[3],...X].join(",");
 for(let s=1;s<maps.length;s++){
 if(top[2]+top[3]-2<2**s)break;
 let z=key+":"+(top[2]%(2**s)), M=maps[s],o=M.get(z);
 if(!o){o=[];M.set(z,o);}for(let h=2;h<=4;h++)if(h!==k&&o[h]!==undefined){let j=o[h],span=P[i+5]-P[j];processed[s]++;if(!best[s]||span<best[s][0])best[s]=[span,P[j],P[i],P[i+5],i-j,Array.from(g.subarray(j,j+5)),top,h,k];}o[k]=i;
 }
}
return {max,N,n:P.length,eligible,best,processed};};
const actual=scan(100000000);
if(actual.n!==5761454||actual.max!==110||
actual.eligible.join()!=="0,0,1406855,169726,21700"||
actual.processed.join()!=="0,16189,14704,11512,5452,405,0"||
actual.best.map(x=>x?.[0]??0).join()!=="0,168,168,168,168,106000,0")throw Error("census");
const trial=(a,b)=>{const out=[];for(let n=a;n<=b;n+=2){let ok=true;for(let p=3;p*p<=n;p+=2)if(n%p===0){ok=false;break;}if(ok)out.push(n);}return out;};
for(const [span,a,b,c,j,A,B] of [actual.best[1],actual.best[5]]){
 const P=trial(a,c);
 if(c-a!==span||P[j]!==b||P.length!==j+6||
    P.slice(1,6).map((p,i)=>(p-P[i])/2).join()!==A.join()||
    P.slice(j+1,j+6).map((p,i)=>(p-P[j+i])/2).join()!==B.join())throw Error("local witness");
}
```

Three retained marks: the [rootless-wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md) separates admissibility from actual gaps; [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates the location of a first drop from the survival of the same local marks; and [prime-ending current](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) cautions against replacing actual intermediate primes by a compressed gap. There is no scale-uniform conclusion.
